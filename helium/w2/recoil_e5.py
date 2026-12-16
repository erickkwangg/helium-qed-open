#!/usr/bin/env python3
"""Task R3 (W2), run 12: the recoil rows of helium 2^3S that need the wave function only.

    python helium/w2/recoil_e5.py --omega 12 --out helium/w2/recoil_rows/o12.json     # one row
    python helium/w2/recoil_e5.py --assemble 8 10 12                                  # the value

What is computed (all estimates; the matrices are exact rationals, the eigenvectors are not):

1. The state of H(x) = H + x delta_M H, delta_M H = P^2/2 = (p1 + p2)^2/2 (PPY17 eq. (10); the
   nuclear kinetic energy, so x stands for m/M), in the fixed 2^3S basis, at x = 0, +-h, +-2h.
   The matrix of P^2 is exact (response.p2_terms, derived in SymPy in run 3).
   From E(x): E^(2,1) = E', E^(2,2) = E''/2, E^(2,3) = E'''/6, the nonrelativistic recoil rows of
   PPY17 eqs. after (9) (they are the Taylor coefficients of E(x)).
   From Q1(x) = <4 pi delta^3(r1)> (exact reduction of states.py) and Q9(x) = <1/r12^3>
   (quadrature): dD = Q1'/(2 pi) and dR3 = Q9', the first-order changes that E^(5,1) needs
   (w2_formulas.e5_recoil_triplet).
2. <P(1/r1^3)>, the Araki-Sucher form at a nucleus (new operator; PPY17 lines 298 to 306 with
   r -> r1): lim [int_{r1 > eps} rho/r1^3 + 4 pi <delta^3(r1)> (gamma + ln eps)].
   With the shell density h(r) of r1 (int h dr = 1, h/r^2 -> Q1 at r = 0) it is
       int_0^inf [h(r)/r^3 - Q1 theta(1 - r)/r] dr + Q1 gamma,
   the pattern of Q60 in quadrature.expectation_values. h comes from quadrature.triangle_rule with
   the roles of the triangle's sides exchanged (outer variable r1, middle r2, inner r12): the
   measure 8 pi^2 r1 r2 r12 and the region are symmetric in the three sides.
3. E^(5,1), the coefficient of m/M in the m alpha^5 correction, as c0 + c1 * y, where
   y = delta_M ln k0 + 1 is the part of delta_M ln k0 that mass polarization causes (the scaling
   part is exactly -1, see w2_formulas.hydrogenic_1s_recoil_inputs; for helium the same scaling
   argument gives delta_M ln k0 = -1 + y with y the change of ln k0 per unit of p1.p2). y is NOT
   computed here: it needs the Bethe logarithm of the perturbed atom. So this script gives no
   value for the m alpha^5 recoil row, only c0 and c1.

Checks that use no reference value (stored in every row):
- Hellmann-Feynman: E' from the differences against the exact <P^2>/2 of the x = 0 vector.
- Scaling: with H + t T (T the kinetic energy) every length scales by 1/(1 + t) exactly, so
  E(t)/E(0) = 1/(1 + t), Q1(t)/Q1(0) = Q9(t)/Q9(0) = (1 + t)^-3. In a fixed basis this holds only
  as far as the basis can follow the perturbed state: the deviation measures what a derivative
  taken in this basis is worth, and enters u.
- Quadrature: norm and <1/r1> by both rules against the exact matrices; h/r^2 at r -> 0 against
  the exact Q1.

Rule for the values, fixed before any production row (run 12; the agent had seen one test row,
Omega = 4 at orders 14 and 10, and knew the published -0.800, 164775.354, -30.620 and 0.006 MHz):
- Production rows: Omega = 8, 10, 12; h = 1e-4; quadrature order 14, and order 10 for the
  quadrature step; scaling check at t = +-1e-3 (order 10 for Q9).
- Value of each quantity: the row of Omega = 12.
- u: twice the change from Omega = 10; plus, for a derivative, the whole difference between the
  five-point and the three-point formula (Q9': three-point only, and the same term is taken from
  Q1' in proportion); plus, for Q1' and Q9', the scaling check's error of the derivative
  (|dev(+t) - dev(-t)|/(2t) times the quantity); plus, for Q9, Q9' and <P(1/r1^3)>, the change
  between the two quadrature orders.
- No value if a check fails: |Hellmann-Feynman| > 1e-9; quadrature norm or <1/r1> off by more
  than 1e-8 (relative), by either rule; or the row of Omega = 10 or 12 missing.
- Compared in this run (after our numbers are pushed): E^(2,1), E^(2,2), E^(2,3) in MHz against
  PYP21 Table 6, as helium minus He+(1s). The m alpha^5 recoil row is not compared: y is missing.

Amendment, pushed before the rows of Omega = 10 and 12 were read (the agent had read the row of
Omega = 8, which the rule uses for nothing, and had run test rows at Omega = 2, 3 and 4; the
sentence above names only the one at Omega = 4):
- E^(2,1) is the expectation value <delta_M H> itself (PPY17's definition), and the exact matrix
  gives it: the value is <P^2>/2 of the x = 0 vector, not the five-point derivative of E(x). Its
  u is twice the change from Omega = 10 plus |five-point derivative - <P^2>/2| (the
  Hellmann-Feynman check). As pushed, u(E^(2,1)) held the whole difference between the five-point
  and the three-point formula. That difference is the three-point formula's own known error,
  h^2/6 times the third derivative of E, 2.4e-8 at Omega = 4 and 8, which is 0.02 MHz in the row:
  forty times the reference's last digit, for a quantity that needs no differences at all. The
  two definitions of the value differ by 1e-15.
  This amendment makes u SMALLER; the owner should judge it. Nothing else is changed.
"""

import argparse
import json
import math
import pathlib
import sys
import time
from fractions import Fraction

import flint
import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
import w2_formulas as fm  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from quadrature import EULER_GAMMA, Evaluator, triangle_rule  # noqa: E402
from rayleigh import build_components  # noqa: E402
from response import _P2Elements  # noqa: E402
from solver import lowest_eigenvalue  # noqa: E402
from states import STATE_SETUPS, TripletState, build_basis  # noqa: E402

H_STEP = Fraction(1, 10**4)
T_STEP = Fraction(1, 10**3)
ORDER, ORDER_LOW = 14, 10
DIGITS = 40


def p2_matrix(basis):
    """Exact matrices (S, M) of the overlap and of P^2 = (p1 + p2)^2 in the antisymmetrized S basis,
    in the solver's normalization (a common factor 2 pi^2 dropped); as in response.p2_exact."""
    el = _P2Elements(2 * max(f.a + f.b + f.c for f in basis) + 12)
    n = len(basis)
    M, S = flint.fmpq_mat(n, n), flint.fmpq_mat(n, n)
    for i, g in enumerate(basis):
        for j in range(i, n):
            f = basis[j]
            s_d, m_d = el.pair(g, f)
            s_x, m_x = el.pair(g, f.swapped())
            S[i, j] = S[j, i] = s_d - s_x
            M[i, j] = M[j, i] = (m_d - m_x) / 2
    return S, M


def matrices(omega, sets=None):
    setup = STATE_SETUPS["2^3S"]
    basis = build_basis("S", sets if sets is not None else setup["sets"], omega)
    comp = build_components(basis, triplet=True)
    S2, M = p2_matrix(basis)
    if S2 != comp.S:
        raise ArithmeticError("the two exact overlap matrices differ")
    return basis, comp, M


def solve_at(basis, comp, perturbation, x, slope, prec=512):
    """The 2^3S state of H + x * perturbation (exact matrices; inverse iteration in arb)."""
    xq = to_fmpq(x)
    H = comp.T - 2 * comp.V + comp.W
    if xq != 0:
        H = H + xq * perturbation
    shift = STATE_SETUPS["2^3S"]["shift"] + Fraction(x) * slope
    energy, vec = lowest_eigenvalue(H, comp.S, shift, prec=prec)
    return TripletState("2^3S", "S", basis, vec, S=comp.S, energy=energy, prec=prec)


def form(state, matrix):
    """x^T M x / x^T S x in arb at the state's precision."""
    old = flint.ctx.prec
    flint.ctx.prec = state.prec
    try:
        xa = flint.arb_mat([[v] for v in state.x])
        return (xa.transpose() * flint.arb_mat(matrix) * xa)[0, 0] / state.s
    finally:
        flint.ctx.prec = old


def density_sums(state, n, chunk=20000):
    """<1/r12^3> and <1/r1> of an S state by the triangle rule (double precision)."""
    ev = Evaluator(state.float_coefficients())
    r1, r2, r, w, _, _, _ = triangle_rule(n)
    norm = q9 = q53 = 0.0
    for start in range(0, r1.size, chunk):
        sl = slice(start, start + chunk)
        a1, a2, a12 = r1[sl], r2[sl], r[sl]
        rho = (ev(a1, a2, a12)[:, 0] - ev(a2, a1, a12)[:, 0]) ** 2
        ww = w[sl] * rho
        norm += float(ww.sum())
        q9 += float((ww / a12**3).sum())
        q53 += float((ww / a1).sum())
    return {"norm": norm, "Q9": q9 / norm, "Q53": q53 / norm}


def nuclear_shell(state, n, chunk=20000):
    """Shell density h(r) of r1 at the outer nodes: the triangle rule with the sides' roles
    exchanged (outer -> r1, middle -> r2, inner -> r12). Returns nodes, weights, h (int h = 1)
    and the quadrature norm."""
    ev = Evaluator(state.float_coefficients())
    mid, inn, out, w, idx, ro, wo = triangle_rule(n)
    h = np.zeros(ro.size)
    for start in range(0, out.size, chunk):
        sl = slice(start, start + chunk)
        a1, a2, a12 = out[sl], mid[sl], inn[sl]
        rho = (ev(a1, a2, a12)[:, 0] - ev(a2, a1, a12)[:, 0]) ** 2
        h += np.bincount(idx[sl], weights=w[sl] * rho, minlength=ro.size)
    norm = float(h.sum())
    return ro, wo, h / wo / norm, norm


def nuclear_araki_sucher(state, n, q1=None):
    """<P(1/r1^3)> of an S state, and three checks of the shell density."""
    ro, wo, h, norm = nuclear_shell(state, n)
    if q1 is None:
        q1 = float(state.Q1().mid())
    inner = ro < 1.0
    value = float(np.sum(wo * (h / ro**3 - np.where(inner, q1 / ro, 0.0))) + q1 * EULER_GAMMA)
    win = (ro > 1e-3) & (ro < 0.1)
    fit = float(np.polyfit(ro[win], h[win] / ro[win] ** 2, 4)[-1])
    return {"value": value, "norm": norm, "Q53": float(np.sum(wo * h / ro)), "Q1_fit": fit}


def five_point(f, h):
    """First to third derivative at 0 from f(-2h), f(-h), f(0), f(h), f(2h); and the three-point
    first derivative."""
    m2, m1, z, p1, p2 = f
    return {"d1": (8 * (p1 - m1) - (p2 - m2)) / (12 * h), "d1_three": (p1 - m1) / (2 * h),
            "d2": (-p2 + 16 * p1 - 30 * z + 16 * m1 - m2) / (12 * h * h),
            "d3": (p2 - 2 * p1 + 2 * m1 - m2) / (2 * h**3)}


def _s(value, digits=DIGITS):
    return value.str(digits, radius=False) if isinstance(value, flint.arb) else repr(value)


def compute_row(omega, sets=None, h=H_STEP, t=T_STEP, order=ORDER, order_low=ORDER_LOW, log=print):
    start = time.time()
    basis, comp, M = matrices(omega, sets)
    log(f"Omega = {omega}: {len(basis)} functions, matrices {time.time() - start:.0f} s")
    half_p2 = M / 2
    slope = Fraction(2183, 1000)                       # <P^2>/2 of 2^3S, for the shift only
    states = {k: solve_at(basis, comp, half_p2, k * h, slope) for k in (-2, -1, 0, 1, 2)}
    st0 = states[0]
    exact_norm = 2 * math.pi**2 * float(st0.s.mid())
    old_prec = flint.ctx.prec
    flint.ctx.prec = st0.prec                          # the differences need the states' precision
    try:
        hq = flint.arb(to_fmpq(h))
        energy = five_point([states[k].energy for k in (-2, -1, 0, 1, 2)], hq)
        q1 = five_point([states[k].Q1() for k in (-2, -1, 0, 1, 2)], hq)
        p2_exact = form(st0, M)
        hellmann_feynman = float((energy["d1"] - p2_exact / 2).mid())
    finally:
        flint.ctx.prec = old_prec
    log(f"  states {time.time() - start:.0f} s; E = {_s(st0.energy, 22)}; <P^2> = {_s(p2_exact, 18)}")
    quad = {}
    for n in (order, order_low):
        quad[n] = {k: density_sums(states[k], n) for k in (-1, 0, 1)}
        log(f"  quadrature order {n}: {time.time() - start:.0f} s; Q9 = {quad[n][0]['Q9']!r}")
    hf = float(h)
    q9_d1 = {n: (quad[n][1]["Q9"] - quad[n][-1]["Q9"]) / (2 * hf) for n in quad}
    nuc = {n: nuclear_araki_sucher(st0, n) for n in (order, order_low)}
    log(f"  <P(1/r1^3)> = {nuc[order]['value']!r} (order {order_low}: {nuc[order_low]['value']!r}); {time.time() - start:.0f} s")
    # the scaling check: H + t T
    scal = {}
    for sign in (-1, 1):
        tt = sign * t
        st = solve_at(basis, comp, comp.T, tt, Fraction(2175, 1000))      # dE/dt = <T> = -E
        tf = float(tt)
        q9t = density_sums(st, order_low)["Q9"]
        flint.ctx.prec = st0.prec
        try:
            dev_e = float(((st.energy / st0.energy) * (1 + to_fmpq(tt)) - 1).mid())
            dev_q1 = float(((st.Q1() / st0.Q1()) * (1 + to_fmpq(tt)) ** 3 - 1).mid())
        finally:
            flint.ctx.prec = old_prec
        scal[sign] = {"E": dev_e, "Q1": dev_q1, "Q9": q9t / quad[order_low][0]["Q9"] * (1 + tf) ** 3 - 1}
    tf = float(t)
    exact_q53 = float(form(st0, comp.V).mid()) / 2
    row = {
        "omega": omega, "N": len(basis), "h": str(h), "t": str(t), "order": order, "order_low": order_low,
        "E": _s(st0.energy), "E_d1": _s(energy["d1"]), "E_d1_three": _s(energy["d1_three"]),
        "E_d2": _s(energy["d2"]), "E_d3": _s(energy["d3"], 20),
        "P2_exact": _s(p2_exact),
        "Q1": _s(st0.Q1()), "Q1_d1": _s(q1["d1"]), "Q1_d1_three": _s(q1["d1_three"]),
        "Q9": quad[order][0]["Q9"], "Q9_low": quad[order_low][0]["Q9"],
        "Q9_d1": q9_d1[order], "Q9_d1_low": q9_d1[order_low],
        "RN1": nuc[order]["value"], "RN1_low": nuc[order_low]["value"],
        "checks": {
            "hellmann_feynman": hellmann_feynman,
            "norm": quad[order][0]["norm"] / exact_norm - 1,
            "Q53": quad[order][0]["Q53"] / exact_q53 - 1,
            "shell_norm": nuc[order]["norm"] / exact_norm - 1,
            "shell_Q53": nuc[order]["Q53"] / exact_q53 - 1,
            "shell_Q1_fit": nuc[order]["Q1_fit"] / float(st0.Q1().mid()) - 1,
            "scaling": {("plus" if s > 0 else "minus"): v for s, v in scal.items()},
            "scaling_derivative_error": {key: abs(scal[1][key] - scal[-1][key]) / (2 * tf) for key in ("E", "Q1", "Q9")},
        },
        "seconds": round(time.time() - start, 1),
    }
    return row


# ------------------------------------------------------------------------------------------------
# the values by the rule of the docstring

def _f(row, key):
    return sp.Float(str(row[key]), DIGITS)


def quantities(row):
    """The quantities of one row that the rule reads (SymPy floats)."""
    return {"E21": _f(row, "P2_exact") / 2, "E22": _f(row, "E_d2") / 2, "E23": _f(row, "E_d3") / 6,
            "Q1": _f(row, "Q1"), "dQ1": _f(row, "Q1_d1"), "Q9": _f(row, "Q9"), "dQ9": _f(row, "Q9_d1"),
            "RN1": _f(row, "RN1")}


def checks_hold(row):
    c = row["checks"]
    return (abs(c["hellmann_feynman"]) <= 1e-9
            and all(abs(c[k]) <= 1e-8 for k in ("norm", "Q53", "shell_norm", "shell_Q53")))


def apply_rule(rows):
    """rows: {omega: row}. Returns (values, u, notes) or (None, None, reason)."""
    omegas = sorted(rows)
    if len(omegas) < 2 or omegas[-1] != 12 or omegas[-2] != 10:
        return None, None, "the rows of Omega = 10 and 12 are needed"
    last, prev = rows[omegas[-1]], rows[omegas[-2]]
    if not checks_hold(last):
        return None, None, "a check of the Omega = 12 row fails"
    q, qp = quantities(last), quantities(prev)
    u = {k: 2 * abs(q[k] - qp[k]) for k in q}
    sde = last["checks"]["scaling_derivative_error"]
    u["E21"] += abs(_f(last, "E_d1") - _f(last, "P2_exact") / 2)       # the amendment in the docstring
    fd_rel = abs(_f(last, "Q1_d1") - _f(last, "Q1_d1_three")) / abs(q["dQ1"])
    u["dQ1"] += fd_rel * abs(q["dQ1"]) + sp.Float(sde["Q1"]) * abs(q["Q1"])
    u["dQ9"] += (fd_rel * abs(q["dQ9"]) + sp.Float(sde["Q9"]) * abs(q["Q9"])
                 + abs(_f(last, "Q9_d1") - _f(last, "Q9_d1_low")))
    u["Q9"] += abs(_f(last, "Q9") - _f(last, "Q9_low"))
    u["RN1"] += abs(_f(last, "RN1") - _f(last, "RN1_low"))
    return q, u, "the row of Omega = 12"


def e5_recoil_coefficients(q, u, lnk0_he, u_lnk0_he, lnk0_1s, u_lnk0_1s):
    """E^(5,1) (helium minus He+(1s)) = c0 + c1 * y, y = delta_M ln k0 + 1, with u(c0) (linear sum
    of the partial derivatives times the u of each input). Units: m alpha^5 (m/M)."""
    y = sp.symbols("y")
    alpha = 1 / fm.ALPHA_INV
    expr = fm.e5_recoil_triplet().subs({fm.Z: 2, fm.alpha: alpha})
    ion = fm.e5_recoil_hydrogenic_1s(fm.lnk0).subs({fm.Z: 2, fm.alpha: alpha})
    inputs = {fm.D: q["Q1"] / (2 * sp.pi), fm.dD: q["dQ1"] / (2 * sp.pi), fm.dR3: q["dQ9"],
              fm.RN3: 2 * q["RN1"], fm.lnk0: lnk0_he}
    u_in = {fm.D: u["Q1"] / (2 * sp.pi), fm.dD: u["dQ1"] / (2 * sp.pi), fm.dR3: u["dQ9"],
            fm.RN3: 2 * u["RN1"], fm.lnk0: u_lnk0_he}
    he = expr.subs(fm.dlnk0, y - 1)
    c1 = sp.N(sp.diff(he, y).subs(inputs), DIGITS)
    ion_value = sp.N(ion.subs(fm.lnk0, lnk0_1s), DIGITS)
    c0 = sp.N(he.subs(y, 0).subs(inputs), DIGITS) - ion_value
    u_c0 = sum(abs(sp.N(sp.diff(he.subs(y, 0), s).subs(inputs), 20)) * u_in[s] for s in inputs)
    u_c0 += abs(sp.N(sp.diff(ion, fm.lnk0).subs(fm.lnk0, lnk0_1s), 20)) * u_lnk0_1s
    parts = {"second_order_delta": sp.N(sp.Rational(4, 3) * 2 * (sp.Rational(19, 30) + sp.log(alpha**-2) - lnk0_he) * inputs[fm.dD], 20),
             "second_order_araki_sucher": sp.N(-sp.Rational(7, 6) / sp.pi * inputs[fm.dR3], 20),
             "nuclear_araki_sucher": sp.N(-sp.Rational(7, 6) * 4 / sp.pi * inputs[fm.RN3], 20),
             "helium_at_y0": sp.N(he.subs(y, 0).subs(inputs), 20), "ion": sp.N(ion_value, 20)}
    return c0, c1, u_c0, parts


def assemble(omegas, out_json, out_txt, row_dir):
    rows = {}
    for omega in omegas:
        path = row_dir / f"o{omega}.json"
        if path.exists():
            rows[omega] = json.loads(path.read_text())
    q, u, note = apply_rule(rows)
    lines = ["R3 (W2), run 12: recoil rows of helium 2^3S that need the wave function only (estimates)",
             "x = m/M multiplies delta_M H = P^2/2; primes are d/dx at x = 0; h = 1e-4",
             "",
             f"{'Omega':>5s} {'N':>4s} {'E^(2,1) = <P^2>/2':>22s} {'E^(2,2)':>18s} {'E^(2,3)':>12s} {'Q1_prime':>18s} {'Q9_prime':>16s} {'<P(1/r1^3)>':>16s}"]
    for omega in sorted(rows):
        r = quantities(rows[omega])
        lines.append(f"{omega:>5d} {rows[omega]['N']:>4d} {float(r['E21']):>22.15f} {float(r['E22']):>18.12f} {float(r['E23']):>12.7f} "
                     f"{float(r['dQ1']):>18.11f} {float(r['dQ9']):>16.12f} {float(r['RN1']):>16.10f}")
    lines += ["", "checks (no reference value): Hellmann-Feynman; quadrature norm, <1/r1>; shell norm, <1/r1>, Q1 from h/r^2;",
              "scaling check: error of a derivative in this basis, relative to the quantity (E, Q1, Q9)"]
    for omega in sorted(rows):
        c = rows[omega]["checks"]
        s = c["scaling_derivative_error"]
        lines.append(f"{omega:>5d}  HF {c['hellmann_feynman']:+.1e}  norm {c['norm']:+.1e}  Q53 {c['Q53']:+.1e}  shell: {c['shell_norm']:+.1e} "
                     f"{c['shell_Q53']:+.1e} {c['shell_Q1_fit']:+.1e}  scaling: {s['E']:.1e} {s['Q1']:.1e} {s['Q9']:.1e}")
    result = {"state": "2^3S", "label": "estimates; rule in the docstring of recoil_e5.py (run 12)",
              "rule_outcome": note, "rows": [rows[o] for o in sorted(rows)]}
    if q is not None:
        ratio = 1 / fm.MASS_RATIO
        values, us = {}, {}
        for k in (1, 2, 3):
            key = f"E2{k}"
            ion = fm.nonrelativistic_recoil_hydrogenic(k).subs(fm.Z, 2)
            factor = ratio**k * fm.mhz_per_unit(2)
            values[f"{key}_MHz"] = sp.N((q[key] - ion) * factor, 25)
            us[f"{key}_MHz"] = sp.N(u[key] * factor, 3)
            values[key], us[key] = sp.N(q[key], 25), sp.N(u[key], 3)
        for key in ("Q1", "dQ1", "Q9", "dQ9", "RN1"):
            values[key], us[key] = sp.N(q[key], 20), sp.N(u[key], 3)
        values["dQ1_mass_polarization"] = sp.N(q["dQ1"] + 3 * q["Q1"], 20)      # exact scaling part taken out
        us["dQ1_mass_polarization"] = sp.N(u["dQ1"] + 3 * u["Q1"], 3)
        values["dQ9_mass_polarization"] = sp.N(q["dQ9"] + 3 * q["Q9"], 20)
        us["dQ9_mass_polarization"] = sp.N(u["dQ9"] + 3 * u["Q9"], 3)
        bethe = json.loads((HERE / "bethe_log_23S.json").read_text())
        c0, c1, u_c0, parts = e5_recoil_coefficients(
            q, u, sp.Float(bethe["values"]["lnk0"], 30), sp.Float(bethe["u"]["lnk0"], 5),
            sp.Float(bethe["hydrogen_lnk0_1s"], 30), sp.Float(bethe["u_hydrogen"], 5))
        mhz = ratio * fm.mhz_per_unit(5)
        result["e5_recoil"] = {
            "what": "E^(5,1), helium minus He+(1s) = c0 + c1 * y, y = delta_M ln k0 + 1 (not computed); no value of the row",
            "c0": str(sp.N(c0, 20)), "c1": str(sp.N(c1, 20)), "u_c0": str(sp.N(u_c0, 3)),
            "c0_MHz": str(sp.N(c0 * mhz, 15)), "c1_MHz": str(sp.N(c1 * mhz, 15)), "u_c0_MHz": str(sp.N(u_c0 * mhz, 3)),
            "parts": {k: str(v) for k, v in parts.items()},
            "lnk0_helium": bethe["values"]["lnk0"], "lnk0_1s": bethe["hydrogen_lnk0_1s"]}
        result["values"] = {k: str(v) for k, v in values.items()}
        result["u"] = {k: str(v) for k, v in us.items()}
        lines += ["", f"values by the rule ({note}); u in brackets",
                  f"E^(2,1) = {values['E21']} ({us['E21']});  helium minus He+: {values['E21_MHz']} MHz ({us['E21_MHz']})",
                  f"E^(2,2) = {values['E22']} ({us['E22']});  helium minus He+: {values['E22_MHz']} MHz ({us['E22_MHz']})",
                  f"E^(2,3) = {values['E23']} ({us['E23']});  helium minus He+: {values['E23_MHz']} MHz ({us['E23_MHz']})",
                  f"Q1' = {values['dQ1']} ({us['dQ1']});  mass-polarization part Q1' + 3 Q1 = {values['dQ1_mass_polarization']} ({us['dQ1_mass_polarization']})",
                  f"Q9' = {values['dQ9']} ({us['dQ9']});  mass-polarization part Q9' + 3 Q9 = {values['dQ9_mass_polarization']} ({us['dQ9_mass_polarization']})",
                  f"<P(1/r1^3)> = {values['RN1']} ({us['RN1']})",
                  "",
                  "E^(5,1), helium minus He+(1s), = c0 + c1 * y with y = delta_M ln k0 + 1 (NOT computed here):",
                  f"  c0 = {sp.N(c0, 15)} ({sp.N(u_c0, 3)}) m alpha^5 (m/M) = {sp.N(c0 * mhz, 10)} MHz ({sp.N(u_c0 * mhz, 3)})",
                  f"  c1 = {sp.N(c1, 15)} m alpha^5 (m/M) = {sp.N(c1 * mhz, 10)} MHz per unit of y",
                  "  no value of the m alpha^5 recoil row is given, and nothing is compared for it"]
    else:
        lines += ["", f"NO values: {note}"]
    out_json.write_text(json.dumps(result, indent=1) + "\n")
    text = "\n".join(lines) + "\n"
    out_txt.write_text(text)
    sys.stdout.write(text)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--omega", type=int)
    ap.add_argument("--out")
    ap.add_argument("--assemble", type=int, nargs="+")
    ap.add_argument("--row-dir", default=str(HERE / "recoil_rows"))
    args = ap.parse_args()
    row_dir = pathlib.Path(args.row_dir)
    if args.assemble:
        assemble(args.assemble, HERE / "recoil_e5_23S.json", HERE / "recoil_e5_23S.txt", row_dir)
        return
    row = compute_row(args.omega)
    out = pathlib.Path(args.out) if args.out else row_dir / f"o{args.omega}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(row, indent=1) + "\n")
    print(json.dumps(row, indent=1))


if __name__ == "__main__":
    main()
