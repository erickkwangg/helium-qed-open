#!/usr/bin/env python3
"""Task R3 (W2), run 15: E_v, the fifth of the seven parts of the alpha^6 m^2/M correction of
helium 2^3S (PYP16 = arXiv:1610.04060v1, herecoil.tex, eq. label `Ev`), from our own numbers.

    python helium/w2/recoil_e6_v.py --omega 12        # one row -> recoil_e6_v_rows/o12.json
    python helium/w2/recoil_e6_v.py --assemble        # the value by the rule -> e6_recoil_v_23S.json, .txt

What E_v is. E_v = sum_i c_i delta_M <Q_i> over 27 operators (w2_formulas.e6_recoil_ev_coefficients,
checked in run 14 on the paper's own printed inputs). delta_M <Q_i> is the first-order change of
<Q_i> under H + x P^2/2, P = p1 + p2. The operators are those of PYP16's first table (label
`oprsQ`), read against P06's Table I in this run, line by line: they are the same operators with
the same numbers, except that PYP16's Q_6 = 4 pi p delta^3(r) p is the operator this project
calls Q6T (P06's Q_6 = 4 pi delta^3(r) P^2 vanishes for a triplet and does not occur). The 27
coefficients are those of P06's E_Q for a triplet (w2_formulas.eq_first_order with sigma = 1),
operator by operator, with E and E4 held fixed: an exact test (tests/test_w2_recoil_e6_v_rows.py).

The method: split the perturbation. P^2/2 = T + p1.p2 with T = (p1^2 + p2^2)/2. So
    delta_M <Q_i> = (d/dt + d/dkappa) <Q_i>   under  H + t T + kappa p1.p2.
- The part of T is known exactly: H + t T only stretches the atom by 1 + t, so
  d<Q_i>/dt = -d_i <Q_i>, d_i = the number of inverse lengths in Q_i (DIMENSIONS below; tested
  exactly by scaling the exponents of a small basis). It needs the unperturbed <Q_i> only, and
  those exist on bases up to Omega = 18 (H3, H5; the inputs of run 2's E_Q).
  "Scaling part":            S = -sum_i c_i d_i <Q_i>.
- The part of p1.p2 is small in the sum (mass polarization; for 2^3S, M is 0.13 % of S; for
  single operators K_i runs from 0.05 % of d_i <Q_i> for Q1 to five times it for Q24; as first
  pushed this line said "about 1 % of the scaling part", which was a guess) and is computed here: the state of H + kappa p1.p2 in the fixed basis at kappa = 0, +-h, +-2h (exact
  matrix P^2/2 - T of run 3 and the solver), the 27 operators at each state by the codes of H3
  and H5 (the four exact reductions in arb, the others by double-precision quadrature), and the
  five-point derivative K_i = d<Q_i>/dkappa.
  "Mass-polarization part":  M = sum_i c_i K_i.
- E_v = S + M. PYP16's Table 3 lists E_v of the atom itself (nothing is subtracted for He+(1s);
  run 14, NOTES.md 20f).
Run 12 took the whole derivative in x by differences in the fixed basis; a fixed basis cannot
follow the stretching exactly (its "scaling check"). Here the stretching part is exact, and
differences are used only for the small part.

A check with a known answer, in every row and for every operator: the states of H + t T at
t = +-1/1000 in the same fixed basis. dev_i(t) = <Q_i>(t)/<Q_i>(0) * (1 + t)^d_i - 1 is zero for
an exact state; |dev_i(t) - dev_i(-t)|/(2t) is the error (relative to <Q_i>) of a derivative
taken by differences in this basis. It tests the operator codes on a perturbed state, the table
of d_i, and how well the basis follows a kinetic perturbation.

RULE, fixed before any production row (run 15). Seen by the agent before this was written:
PYP16's Table 3 (E_v = -58.048 06 for 2^3S) and both of its operator tables in full, including
every printed delta_M <Q_i> (run 14 typed them into recoil_e6_v_formula_check.py); every number
of runs 2 and 12; one test row of this script at Omega = 6 (it runs in 338 s; its unperturbed
values equal the stored ones of H3 and H5 to 1e-14; Hellmann-Feynman -1e-10; scaling errors of
1e-5 to 1e-2, relative, in that small basis; K_i of the size the printed tables imply); and the
two slow tests at Omega = 3 (tests/test_w2_recoil_e6_v_slow.py).
- Production rows: Omega = 8, 10, 12 (235, 411, 658 functions). h = 1/100; t = 1/1000.
  Quadrature orders: 14 for the operators of H3 (Q9, Q18, Q25) and 10 for those of H5, which are
  the orders of the stored unperturbed values; 10 and 8 at kappa = +-h for the quadrature step.
- Coefficients: c_i(E, E4) with E and E4 of run 2 (eq_23S.json; the row of each basis).
- S: from the stored unperturbed values of H3 and H5 (eq_23S.operator_values), one row for each of
  Omega = 10 ... 18. Value: the row of Omega = 18 (the largest basis, as run 2's rule for E_Q).
  u(S) = twice |S(18) - S(16)|.
- M: one row for each of Omega = 8, 10, 12, with the coefficients of the Omega = 18 row.
  Value: the row of Omega = 12. u(M) = twice |M(12) - M(10)|
    + sum_i |c_i| * (the change of the three-point K_i with the quadrature order)
    + sum_i |c_i| * 4 h^2 |K_i(five-point) - K_i(three-point)|
      (the five-point formula's leading error is 4 h^4 a_5 and the three-point one's is h^2 a_3,
       a_n the Taylor coefficients in kappa; this term assumes |a_5| <= |a_3|)
    + sum_i |c_i| * (the scaling check's derivative error of operator i, relative) / d_i * |K_i|
      (the basis's relative error on the known stretching response, applied to the small response).
- E_v = S(18) + M(12); u = u(S) + u(M).
- No value if: a row of Omega = 10 or 12 is missing; or, in the row of Omega = 12, a quadrature
  check at kappa = 0 is off by more than 1e-8 (the norm by both rules, <1/r12> and <T> against
  the exact matrices, Q1 by the contact rule against the exact reduction); or the five-point
  dE/dkappa differs from the exact <p1.p2> by more than 1e-9 (Hellmann-Feynman); or an
  unperturbed value of that row differs from the stored value of H3 or H5 at Omega = 12 by more
  than 1e-9 (absolute; they are the same code on the same basis).
- Reported and not in u: the scaling check in full (sum_i |c_i| * error_i * |<Q_i>|), which would
  be the uncertainty if the stretching part were taken by differences; and the sum of
  |c_i| * twice the last step of K_i term by term, without cancellation.
- Compared in this run, after our number is pushed: E_v against PYP16 Table 3 (a target record),
  as a row "E_v of E^(6,1)" of compare_w2.py. The 27 values delta_M <Q_i> are stored; PYP16's
  printed ones have no target record and are not compared.
All values are estimates.
"""

import argparse
import json
import math
import pathlib
import sys
import time
from fractions import Fraction

import flint
import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
sys.path.insert(0, str(HERE.parents[0] / "checks" / "h5"))
import eq_23S  # noqa: E402
import recoil_e5 as re5  # noqa: E402
import table4_ops as T4  # noqa: E402
import w2_formulas as fm  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from quadrature import expectation_values  # noqa: E402

mp.mp.dps = 40

H_STEP = Fraction(1, 100)
T_STEP = Fraction(1, 1000)
ORDERS = {"h3": 14, "h5": 10, "h3_low": 10, "h5_low": 8}
OMEGAS = (8, 10, 12)
ROW_DIR = HERE / "recoil_e6_v_rows"
OUT_JSON, OUT_TXT = HERE / "e6_recoil_v_23S.json", HERE / "e6_recoil_v_23S.txt"

# the number of inverse lengths in each operator (names of this project; PYP16's Q_6 is Q6T)
DIMENSIONS = {"Q1": 3, "Q3": 4, "Q4": 5, "Q6T": 5, "Q7": 1, "Q8": 2, "Q9": 3, "Q11": 2, "Q12": 2, "Q13": 2,
              "Q14": 3, "Q15": 3, "Q16": 3, "Q17": 3, "Q18": 4, "Q19": 3, "Q20": 3, "Q21": 4, "Q22": 4,
              "Q23": 4, "Q24": 4, "Q25": 5, "Q26": 4, "Q27": 4, "Q28": 5, "Q29": 5, "Q30": 5}
EXACT = ("Q1", "Q3", "Q6T", "Q7")
H3_QUAD = ("Q9", "Q18", "Q25")
H5_BULK = ("Q8", "Q11", "Q12", "Q13", "Q14", "Q15", "Q16", "Q17", "Q19", "Q20", "Q21", "Q22", "Q23", "Q24",
           "Q26", "Q27", "Q28", "Q29", "Q30")
OPERATORS = tuple(DIMENSIONS)


def name_of(index):
    """This project's name of PYP16's operator Q_index."""
    return "Q6T" if index == 6 else f"Q{index}"


def coefficients(E, E4):
    """{name: c_i} for Z = 2."""
    return {name_of(i): c for i, c in fm.e6_recoil_ev_coefficients(E, E4, charge=2).items()}


# ------------------------------------------------------------------------------------------------
# one row

def operators_at(state, comp, order_h3, order_h5):
    """The 27 operators at a state (strings: 40 digits for the exact reductions, repr of a float
    for the quadratures), and the quadrature checks of this state."""
    exact = {"Q1": state.Q1(), "Q3": state.Q3(), "Q6T": state.Q6T(), "Q7": re5.form(state, comp.W)}
    kinetic = float(re5.form(state, comp.T).mid())
    h3 = expectation_values(state, n=order_h3, q6t=float(exact["Q6T"].mid()))
    bulk = T4.bulk_operators(state, n=order_h5)
    contact = T4.contact_operators(state)
    values = {k: v.str(40, radius=False) for k, v in exact.items()}
    values.update({k: repr(h3[k]) for k in H3_QUAD})
    values.update({k: repr(bulk[k]) for k in H5_BULK})
    values["Q4"] = repr(contact["Q4"])
    norm_exact = 2 * math.pi**2 * float(state.s.mid())
    checks = {"norm_h3": h3["norm_quadrature"] / norm_exact - 1,
              "Q7_h3": h3["Q7"] / float(exact["Q7"].mid()) - 1,
              "T_h3": h3["T"] / kinetic - 1,
              "norm_h5": bulk["norm_quadrature"] / norm_exact - 1,
              "T_h5": bulk["T_check"] / kinetic - 1,
              "Q1_contact": contact["Q1_contact"] / float(exact["Q1"].mid()) - 1}
    return {k: values[k] for k in OPERATORS}, checks


def compute_row(omega, sets=None, h=H_STEP, t=T_STEP, orders=None, log=print):
    orders = dict(ORDERS if orders is None else orders)
    start = time.time()
    basis, comp, M = re5.matrices(omega, sets)
    p1p2 = M / 2 - comp.T                                   # exact matrix of p1.p2 (run 3's P^2, the solver's T)
    log(f"Omega = {omega}: {len(basis)} functions, matrices {time.time() - start:.0f} s")
    slope = Fraction(7442, 10**6)                           # <p1.p2> of 2^3S, for the shift only
    values, checks, energies = {}, {}, {}
    st0 = None
    for k in (0, -2, -1, 1, 2):
        st = re5.solve_at(basis, comp, p1p2, k * h, slope)
        if k == 0:
            st0 = st
        energies[str(k)] = st.energy.str(40, radius=False)
        values[str(k)], checks[str(k)] = operators_at(st, comp, orders["h3"], orders["h5"])
        log(f"  kappa = {k} h: {time.time() - start:.0f} s")
        if k in (-1, 1):
            low, _ = operators_at(st, comp, orders["h3_low"], orders["h5_low"])
            values.setdefault("low", {})[str(k)] = low
    old = flint.ctx.prec
    flint.ctx.prec = st0.prec
    try:
        p1p2_exact = re5.form(st0, p1p2).str(40, radius=False)
    finally:
        flint.ctx.prec = old
    scaling = {}
    for sign in (-1, 1):
        st = re5.solve_at(basis, comp, comp.T, sign * t, Fraction(2175, 1000))      # dE/dt = <T> = -E
        scaling[str(sign)], _ = operators_at(st, comp, orders["h3"], orders["h5"])
        scaling[f"E{sign:+d}"] = st.energy.str(40, radius=False)
        log(f"  t = {sign} * {t}: {time.time() - start:.0f} s")
    return {"omega": omega, "N": len(basis), "h": str(h), "t": str(t), "orders": orders,
            "E": energies, "p1p2_exact": p1p2_exact,
            "values": {k: values[k] for k in ("-2", "-1", "0", "1", "2")}, "values_low": values["low"],
            "scaling": scaling, "checks": checks["0"], "seconds": round(time.time() - start, 1)}


# ------------------------------------------------------------------------------------------------
# the quantities of a row, and the rule

def _m(x):
    return mp.mpf(str(x))


def five_point(node, h):
    """d/dkappa at 0 from the values at -2h, -h, h, 2h (node: {'-2': .., '-1': .., '1': .., '2': ..})."""
    return (8 * (_m(node["1"]) - _m(node["-1"])) - (_m(node["2"]) - _m(node["-2"]))) / (12 * h)


def three_point(node, h):
    return (_m(node["1"]) - _m(node["-1"])) / (2 * h)


def row_quantities(row):
    """For every operator of a row: K (five-point), the three-point K, the quadrature step of the
    three-point K, and the scaling check's derivative error (relative to <Q>)."""
    h, t = _m(Fraction(row["h"]).numerator) / Fraction(row["h"]).denominator, _m(Fraction(row["t"]).numerator) / Fraction(row["t"]).denominator
    out = {}
    for name in OPERATORS:
        node = {k: row["values"][k][name] for k in ("-2", "-1", "1", "2")}
        k5, k3 = five_point(node, h), three_point(node, h)
        k3_low = three_point({k: row["values_low"][k][name] for k in ("-1", "1")}, h)
        q0 = _m(row["values"]["0"][name])
        d = DIMENSIONS[name]
        dev = {s: _m(row["scaling"][str(s)][name]) / q0 * (1 + s * t) ** d - 1 for s in (-1, 1)}
        out[name] = {"Q": q0, "K": k5, "K_three": k3,
                     "quadrature_step": mp.mpf(0) if name in EXACT else abs(k3 - k3_low),
                     "scaling_error": abs(dev[1] - dev[-1]) / (2 * t), "scaling_dev": dev}
    energy = {k: row["E"][k] for k in ("-2", "-1", "1", "2")}
    out["_hellmann_feynman"] = five_point(energy, h) - _m(row["p1p2_exact"])
    return out


def stored_rows():
    """The scaling part from the stored unperturbed values of H3 and H5, one row per Omega of run 2:
    {omega: {"E", "E4", "Q": {name: value}, "c": {name: c}, "S"}} (mpmath numbers)."""
    eq = json.loads((HERE / "eq_23S.json").read_text())
    rows = {}
    for r in eq["rows"]:
        Q, E = eq_23S.operator_values(r["omega"])
        e4 = sp.Float(r["E4"], 30)
        c = {k: _m(sp.N(v, 40)) for k, v in coefficients(E, e4).items()}
        q = {k: _m(sp.N(Q[k], 40)) for k in OPERATORS}
        rows[r["omega"]] = {"E": _m(sp.N(E, 40)), "E4": _m(r["E4"]), "Q": q, "c": c,
                            "S": -sum(c[k] * DIMENSIONS[k] * q[k] for k in OPERATORS)}
    return rows


def guards(row, quantities, stored):
    """The reasons for 'no value' in the row of the largest Omega (an empty list if none)."""
    bad = [f"quadrature check {k} = {v:+.1e}" for k, v in row["checks"].items() if abs(v) > 1e-8]
    if abs(quantities["_hellmann_feynman"]) > 1e-9:
        bad.append(f"Hellmann-Feynman {float(quantities['_hellmann_feynman']):+.1e}")
    if row["omega"] not in stored:
        bad.append("no stored unperturbed values at this Omega")
    else:
        for name in OPERATORS:
            diff = quantities[name]["Q"] - stored[row["omega"]]["Q"][name]
            if abs(diff) > 1e-9:
                bad.append(f"unperturbed {name} differs from the stored value by {float(diff):+.1e}")
    return bad


def apply_rule(rows, stored):
    """rows: {omega: row}; stored: stored_rows(). Returns (result dict, note); result is None if
    the rule gives no value."""
    omegas = sorted(rows)
    if len(omegas) < 2 or omegas[-1] != 12 or omegas[-2] != 10:
        return None, "the rows of Omega = 10 and 12 are needed"
    top, below = max(stored), sorted(stored)[-2]
    c = stored[top]["c"]
    q = {o: row_quantities(rows[o]) for o in omegas}
    bad = guards(rows[12], q[12], stored)
    if bad:
        return None, "no value: " + "; ".join(bad)
    h = _m(1) / 100
    M = {o: sum(c[k] * q[o][k]["K"] for k in OPERATORS) for o in omegas}
    last = q[12]
    terms = {
        "basis": 2 * abs(M[12] - M[10]),
        "quadrature": sum(abs(c[k]) * last[k]["quadrature_step"] for k in OPERATORS),
        "differences": sum(abs(c[k]) * 4 * h**2 * abs(last[k]["K"] - last[k]["K_three"]) for k in OPERATORS),
        "scaling_in_proportion": sum(abs(c[k]) * last[k]["scaling_error"] / DIMENSIONS[k] * abs(last[k]["K"])
                                     for k in OPERATORS),
    }
    u_M = sum(terms.values())
    S, u_S = stored[top]["S"], 2 * abs(stored[top]["S"] - stored[below]["S"])
    delta = {k: -DIMENSIONS[k] * stored[top]["Q"][k] + last[k]["K"] for k in OPERATORS}
    u_delta = {k: 2 * DIMENSIONS[k] * abs(stored[top]["Q"][k] - stored[below]["Q"][k])
               + 2 * abs(last[k]["K"] - q[10][k]["K"]) + last[k]["quadrature_step"]
               + 4 * h**2 * abs(last[k]["K"] - last[k]["K_three"])
               + last[k]["scaling_error"] / DIMENSIONS[k] * abs(last[k]["K"]) for k in OPERATORS}
    result = {
        "E_v": S + M[12], "u": u_S + u_M, "S": S, "u_S": u_S, "M": M[12], "u_M": u_M,
        "u_M_terms": terms, "M_rows": M, "S_rows": {o: stored[o]["S"] for o in sorted(stored)},
        "coefficients": c, "delta_M_Q": delta, "u_delta_M_Q": u_delta, "quantities": q,
        "not_in_u": {
            "scaling_in_full": sum(abs(c[k]) * last[k]["scaling_error"] * abs(last[k]["Q"]) for k in OPERATORS),
            "basis_term_by_term": sum(abs(c[k]) * 2 * abs(last[k]["K"] - q[10][k]["K"]) for k in OPERATORS)},
        "stored_top": top, "stored_below": below,
    }
    return result, f"S of Omega = {top}, M of Omega = 12"


def _g(x, digits=12):
    return mp.nstr(x, digits)


def assemble(row_dir=ROW_DIR, out_json=OUT_JSON, out_txt=OUT_TXT):
    rows = {}
    for omega in OMEGAS:
        path = row_dir / f"o{omega}.json"
        if path.exists():
            rows[omega] = json.loads(path.read_text())
    stored = stored_rows()
    res, note = apply_rule(rows, stored)
    lines = ["R3 (W2), run 15: E_v of the alpha^6 m^2/M correction of helium 2^3S (estimates)",
             "E_v = sum_i c_i delta_M <Q_i>;  delta_M <Q_i> = -d_i <Q_i> + K_i,  K_i = d<Q_i>/dkappa under H + kappa p1.p2",
             "",
             "scaling part S = -sum_i c_i d_i <Q_i> from the stored unperturbed values (H3, H5; run 2):",
             f"{'Omega':>5s} {'S':>20s}"]
    for o in sorted(stored):
        lines.append(f"{o:>5d} {mp.nstr(stored[o]['S'], 14):>20s}")
    q = {o: row_quantities(rows[o]) for o in sorted(rows)}
    c_top = stored[max(stored)]["c"]
    lines += ["", "mass-polarization part M = sum_i c_i K_i (five-point derivative, h = 1/100; coefficients of the largest stored Omega):",
              f"{'Omega':>5s} {'N':>4s} {'M':>20s} {'Hellmann-Feynman':>17s} {'largest scaling error':>22s} {'seconds':>8s}"]
    for o in sorted(rows):
        worst = max(OPERATORS, key=lambda k: q[o][k]["scaling_error"])
        lines.append(f"{o:>5d} {rows[o]['N']:>4d} {mp.nstr(sum(c_top[k] * q[o][k]['K'] for k in OPERATORS), 14):>20s} "
                     f"{float(q[o]['_hellmann_feynman']):>+17.1e} {float(q[o][worst]['scaling_error']):>15.1e} ({worst:>4s}) {rows[o]['seconds']:>8.0f}")
    out = {"state": "2^3S", "label": "estimates; rule in the docstring of recoil_e6_v.py (run 15)", "rule_outcome": note,
           "rows": {str(o): {"N": rows[o]["N"], "seconds": rows[o]["seconds"], "checks": rows[o]["checks"],
                             "hellmann_feynman": float(q[o]["_hellmann_feynman"]),
                             "K": {k: _g(q[o][k]["K"], 15) for k in OPERATORS},
                             "scaling_error": {k: float(q[o][k]["scaling_error"]) for k in OPERATORS}}
                    for o in sorted(rows)},
           "S_rows": {str(o): _g(stored[o]["S"], 16) for o in sorted(stored)}}
    if res is None:
        lines += ["", f"NO value: {note}"]
    else:
        khz = _m(sp.N(fm.mhz_per_unit(6) / fm.MASS_RATIO, 30)) * 1000
        t = res["u_M_terms"]
        out["values"] = {"E_v": _g(res["E_v"], 16), "S": _g(res["S"], 16), "M": _g(res["M"], 16),
                         "E_v_kHz": _g(res["E_v"] * khz, 12)}
        out["u"] = {"E_v": _g(res["u"], 3), "S": _g(res["u_S"], 3), "M": _g(res["u_M"], 3),
                    "E_v_kHz": _g(res["u"] * khz, 3)}
        out["u_M_terms"] = {k: _g(v, 3) for k, v in t.items()}
        out["not_in_u"] = {k: _g(v, 3) for k, v in res["not_in_u"].items()}
        out["inputs"] = {"E": _g(stored[res["stored_top"]]["E"], 22), "E4": _g(stored[res["stored_top"]]["E4"], 17),
                         "stored_omega": res["stored_top"], "stored_omega_below": res["stored_below"]}
        out["coefficients"] = {k: _g(res["coefficients"][k], 20) for k in OPERATORS}
        out["delta_M_Q"] = {k: _g(res["delta_M_Q"][k], 14) for k in OPERATORS}
        out["u_delta_M_Q"] = {k: _g(res["u_delta_M_Q"][k], 3) for k in OPERATORS}
        last = res["quantities"][12]
        lines += ["", f"per operator, rows of Omega = {res['stored_top']} (<Q>) and 12 (K):",
                  f"{'':5s} {'d':>2s} {'c_i':>14s} {'<Q_i>':>18s} {'K_i':>16s} {'delta_M <Q_i>':>18s} {'u':>9s} {'scaling err':>12s} {'c_i delta_M <Q_i>':>18s}"]
        for k in OPERATORS:
            lines.append(f"{k:5s} {DIMENSIONS[k]:>2d} {mp.nstr(res['coefficients'][k], 10):>14s} "
                         f"{mp.nstr(stored[res['stored_top']]['Q'][k], 12):>18s} {mp.nstr(last[k]['K'], 10):>16s} "
                         f"{mp.nstr(res['delta_M_Q'][k], 12):>18s} {float(res['u_delta_M_Q'][k]):>9.1e} "
                         f"{float(last[k]['scaling_error']):>12.1e} {mp.nstr(res['coefficients'][k] * res['delta_M_Q'][k], 12):>18s}")
        lines += ["", f"value by the rule ({note}); u in brackets",
                  f"S   = {_g(res['S'], 14)} ({_g(res['u_S'], 3)})",
                  f"M   = {_g(res['M'], 14)} ({_g(res['u_M'], 3)})   terms of u(M): basis {_g(t['basis'], 3)}, quadrature {_g(t['quadrature'], 3)}, "
                  f"differences {_g(t['differences'], 3)}, scaling in proportion {_g(t['scaling_in_proportion'], 3)}",
                  f"E_v = {_g(res['E_v'], 14)} ({_g(res['u'], 3)}) alpha^6 m^2/M = {_g(res['E_v'] * khz, 9)} kHz ({_g(res['u'] * khz, 3)})",
                  f"not in u: the scaling check in full {_g(res['not_in_u']['scaling_in_full'], 3)}; "
                  f"twice the last step of K_i term by term {_g(res['not_in_u']['basis_term_by_term'], 3)}"]
    out_json.write_text(json.dumps(out, indent=1) + "\n")
    text = "\n".join(lines) + "\n"
    out_txt.write_text(text)
    sys.stdout.write(text)
    return res, note


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--omega", type=int)
    ap.add_argument("--out")
    ap.add_argument("--assemble", action="store_true")
    ap.add_argument("--row-dir", default=str(ROW_DIR))
    args = ap.parse_args()
    row_dir = pathlib.Path(args.row_dir)
    if args.assemble:
        assemble(row_dir)
        return
    row = compute_row(args.omega)
    out = pathlib.Path(args.out) if args.out else row_dir / f"o{args.omega}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(row, indent=1) + "\n")
    print(json.dumps({k: row[k] for k in ("omega", "N", "checks", "seconds")}, indent=1))


if __name__ == "__main__":
    main()
