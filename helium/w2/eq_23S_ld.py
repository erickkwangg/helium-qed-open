#!/usr/bin/env python3
"""Task R3d (W2), item 3: the row of the largest basis behind the m alpha^4 row and E_Q of helium
2^3S, with the wave function evaluated in long double. Estimates.

    python helium/checks/h5/solve_cache.py --state 2^3S --omegas 14 18 --cache DIR
    python helium/w2/eq_23S_ld.py --row 18 --piece bulk --cache DIR     # pieces: h3, bulk, contact, orbit
    python helium/w2/eq_23S_ld.py --assemble                            # the rule -> eq_23S_ld.json, .txt

Why. Run 2's rule takes the largest basis, Omega = 18, and that stored row is limited by rounding,
not by the basis (NOTES.md 8b): the double-precision sums over 1945 basis functions lose seven to
nine digits. Run 21 chose option (a) of 8b for this task: the rule stays, the arithmetic gets better.

STATEMENT, written and pushed before any long-double row was computed (R3d run 1, 2026-12-18).
- What is recomputed, for a basis Omega: every quadrature value behind eq_23S.row, by the stored
  functions with the stored rules and orders:
    Q9, Q18, Q25            quadrature.expectation_values, n = 14            (H3's rows)
    twenty operators        table4_ops.bulk_operators, n = 10, and Q4 from
                            table4_ops.contact_operators                     (H5's rows)
    the orbit-orbit value   orbit_orbit.orbit_orbit, n = 10                  (run 2's rows)
  The one change: F = sum of coefficient times basis function, and its partial derivatives, are
  summed in long double (x87 extended, 64-bit mantissa; coefficients read as long double from the
  solver's 60-digit strings, monomials and exponentials in long double), then rounded to double.
  Everything after that is the stored code, in double, unchanged. The exact reductions (E, Q1,
  Q3, Q6T, Q7) are not quadratures; they are the stored ones of the same basis.
- The rule for the value and for u is run 2's (eq_23S.py), unchanged: the value is the row of the
  largest basis, Omega = 18; u is twice |row(18) - row(16)| plus the change with the quadrature
  order of the orbit-orbit term (the stored one, of Omega = 10). The row of Omega = 16 is the
  stored double-precision row.
- Control: the row of Omega = 14 recomputed the same way, against its stored row.
- No value if a piece of either row is missing, or if a guard fails. Every threshold is read by
  this script from a stored row; none is typed:
    G1  the control: |E4| and |E_Q| of the long-double row of Omega = 14 differ from the stored
        row of Omega = 14 by no more than the stored step of that quantity from Omega = 14 to 16
        (the smallest basis step on record);
    G2  the three self-checks that showed the rounding in 8b, on the long-double row of
        Omega = 18: the quadrature of <1/r12> against its exact value (H3's rule), the kinetic
        energy by quadrature against the exact one (H5's rule), and Q1 from the contact
        evaluation against the exact Q1. Each must be no larger than the same check of the
        stored row of Omega = 16, the row that u is taken against;
    G3  the orbit-orbit kernel times 1/r1 against Q24 of the same long-double row: no larger
        than the same check of the stored row of Omega = 16.
  If a guard fails, run 2's row stays the project's row and the notes say why.
- Reported and not in the rule: long double minus double for every operator of Omega = 18 (a
  measurement of the stored row's rounding); the control's differences.
- If the rule gives a value, it is the project's m alpha^4 row and E_Q (the same rule on better
  arithmetic), and run 2's rows stay in the table beside it as cross-checks. The totals that
  hold E_Q or E4 (e6_total_23S.py and the recoil parts) are not recomputed here; the notes say
  by how much the new values differ from the ones they used.
- Compared after our numbers are pushed: two new rows of compare_w2.py, against the same target
  records as run 2's rows (P06 Table II for E_Q; PYP21 Table 6 for the m alpha^4 row).
- Seen before this was written (not blind): every stored row (8b), both published values, the
  fact that the stored row of Omega = 16 lies closer to them than the row of Omega = 18, and the
  blind checker's statement that its own values of both agree with the published ones (journal,
  R3c run 35). I expect the new row to lie within about 1e-9 of the stored row of Omega = 16.
  Nothing of this run's long-double code had been run on any basis when this was pushed.

ADDENDUM, written after the rule's outcome and its comparison had been seen (same run, 05:10 UTC),
and pushed before any long-double piece of Omega = 16 was computed.
- What the statement did not think through: the stored row of Omega = 16, the row u is taken
  against, has a rounding error of its own, and nobody has measured it. Scaled with the
  self-checks between the stored rows of Omega = 14 and 18 it lies somewhere between 1e-10 and
  3e-9 in E4 (about three times that in E_Q): as large as the step that gives u (3.5e-10 in E4,
  1.4e-9 in E_Q), or larger. One sign of it: in both quantities the step from Omega = 14 to 16
  and the step from 16 to 18 have opposite signs.
- What is computed: the row of Omega = 16 in long double, by the same pipeline as the other two.
- What is done with it, decided now: the value does not change (the long-double row of
  Omega = 18). u becomes the LARGER of (a) the u of the statement, already pushed, and (b) the
  same rule with the long-double row of Omega = 16 in place of the stored one. So the addendum
  can widen u and cannot narrow it. Both are printed. If a piece of the row is missing, u stays
  (a) and the notes say that the question is open.
- Reported, not a guard: the four self-checks of the new row, and long double minus double.
- Seen before this was written: everything in the statement's list; the rule's outcome
  (eq_23S_ld.json as pushed in 0d4a35b); and both new rows of compare_w2_output.txt, 'agree' with
  differences +3.28e-4 MHz and +6.2e-8. A larger u cannot change either verdict.
"""

import argparse
import json
import math
import pathlib
import sys
import time
from collections import defaultdict
from fractions import Fraction

import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
sys.path.insert(0, str(HERE.parents[0] / "checks" / "h5"))
import eq_23S as eq  # noqa: E402
import hessian as hs  # noqa: E402
import orbit_orbit as oo_mod  # noqa: E402
import quadrature as qd  # noqa: E402
import table4_ops as T  # noqa: E402
import w2_formulas as fm  # noqa: E402
from states import load_cached_state  # noqa: E402

LD = np.longdouble
ROW_DIR = HERE / "eq_23S_ld_rows"
OUT_JSON, OUT_TXT = HERE / "eq_23S_ld.json", HERE / "eq_23S_ld.txt"
CHECKS = HERE.parents[0] / "checks"
PIECES = ("h3", "bulk", "contact", "orbit")
TOP, BELOW, CONTROL = 18, 16, 14
H3_N, H5_N, ORBIT_N = 14, 10, 10          # the orders of the stored rows
POINTS = 2000                              # points per long-double block (memory only)


# ------------------------------------------------------------------------------------------------
# Long-double sums over the basis

def _ld(value):
    """A rational exponent (flint fmpq, Fraction or integer) as a long double."""
    f = Fraction(str(value))
    return LD(f.numerator) / LD(f.denominator)


def ld_coefficients(state):
    """As TripletState.float_coefficients, with long-double values read from decimal strings."""
    out = defaultdict(dict)
    for c, f in zip(state.x, state.basis):
        key, k = (f.alpha, f.beta), (f.a, f.b, f.c)
        out[key][k] = out[key].get(k, LD(0)) + LD(c.mid().str(40, radius=False))
    return dict(out)


def _evaluate(groups, r1, r2, r12, width):
    out = np.zeros((r1.size, width))
    for start in range(0, r1.size, POINTS):
        sl = slice(start, start + POINTS)
        a1, a2, a12 = (np.asarray(v[sl], dtype=LD) for v in (r1, r2, r12))
        acc = np.zeros((a1.size, width), dtype=LD)
        for al, be, powers, C in groups:
            top = powers.max(axis=0)
            p1 = a1[:, None] ** np.arange(top[0] + 1)
            p2 = a2[:, None] ** np.arange(top[1] + 1)
            p12 = a12[:, None] ** np.arange(top[2] + 1)
            mon = p1[:, powers[:, 0]] * p2[:, powers[:, 1]] * p12[:, powers[:, 2]]
            acc += (mon @ C) * np.exp(-al * a1 - be * a2)[:, None]
        out[sl] = acc.astype(np.float64)
    return out


class EvaluatorLD(qd.Evaluator):
    """quadrature.Evaluator (F, F_1, F_2, F_12) with the sums in long double; returns doubles."""

    def __init__(self, coefficients):
        self.groups = []
        for (alpha, beta), coeffs in coefficients.items():
            mons = sorted(set(coeffs) | {(a - 1, b, c) for a, b, c in coeffs if a > 0}
                          | {(a, b - 1, c) for a, b, c in coeffs if b > 0}
                          | {(a, b, c - 1) for a, b, c in coeffs if c > 0})
            index = {m: k for k, m in enumerate(mons)}
            al, be = _ld(alpha), _ld(beta)
            C = np.zeros((len(mons), 4), dtype=LD)
            for (a, b, c), x in coeffs.items():
                x = LD(x)
                k = index[(a, b, c)]
                C[k, 0] += x
                C[k, 1] += -al * x
                C[k, 2] += -be * x
                if a:
                    C[index[(a - 1, b, c)], 1] += a * x
                if b:
                    C[index[(a, b - 1, c)], 2] += b * x
                if c:
                    C[index[(a, b, c - 1)], 3] += c * x
            self.groups.append((al, be, np.array(mons, dtype=int), C))

    def __call__(self, r1, r2, r12, chunk=None):
        return _evaluate(self.groups, r1, r2, r12, 4)


class Evaluator2LD(hs.Evaluator2):
    """hessian.Evaluator2 (F and its partials to second order) with the sums in long double."""

    def __init__(self, coefficients):
        self.groups = []
        for (alpha, beta), coeffs in coefficients.items():
            al, be = _ld(alpha), _ld(beta)
            polys = {}
            for name in hs.PARTIALS:
                p = {k: LD(v) for k, v in coeffs.items()}
                for var in (name.split(",") if name else []):
                    p = hs._derive(p, var, al, be)
                polys[name] = p
            mons = sorted(set().union(*[set(p) for p in polys.values()]))
            index = {m: k for k, m in enumerate(mons)}
            C = np.zeros((len(mons), len(hs.PARTIALS)), dtype=LD)
            for j, name in enumerate(hs.PARTIALS):
                for m, x in polys[name].items():
                    C[index[m], j] += x
            self.groups.append((al, be, np.array(mons, dtype=int), C))

    def __call__(self, r1, r2, r12):
        return _evaluate(self.groups, r1, r2, r12, len(hs.PARTIALS))


class long_double:
    """Context: the stored pipelines build their evaluators in long double for this state."""

    def __init__(self, state):
        self.state = state

    def __enter__(self):
        self.saved = (qd.Evaluator, T.Evaluator2, oo_mod.Evaluator2)
        qd.Evaluator, T.Evaluator2, oo_mod.Evaluator2 = EvaluatorLD, Evaluator2LD, Evaluator2LD
        self.state.float_coefficients = lambda: ld_coefficients(self.state)
        return self.state

    def __exit__(self, *exc):
        qd.Evaluator, T.Evaluator2, oo_mod.Evaluator2 = self.saved
        del self.state.float_coefficients
        return False


# ------------------------------------------------------------------------------------------------
# One piece of one row

def compute_piece(state, piece):
    """The stored function of the piece, on the given state (whatever evaluators are in force)."""
    if piece == "h3":
        res = qd.expectation_values(state, n=H3_N, q6t=float(state.Q6T().mid()))
        return {k: res[k] for k in ("Q9", "Q18", "Q25", "Q7", "T", "norm_quadrature", "norm_exact")}
    if piece == "bulk":
        return T.bulk_operators(state, n=H5_N)
    if piece == "contact":
        res = T.contact_operators(state)
        return {"Q4": res["Q4"], "Q1_contact": res["Q1_contact"]}
    if piece == "orbit":
        return oo_mod.orbit_orbit(state, n=ORBIT_N)
    raise ValueError(piece)


def run_piece(omega, piece, cache, arithmetic="longdouble"):
    state = load_cached_state(pathlib.Path(cache) / f"23S_{omega}.json")
    stored_e = stored_h3(omega)["exact"]["E"]
    assert abs(float(state.energy.mid()) - float(stored_e)) < 1e-13, "not the stored state"
    t = time.time()
    if arithmetic == "longdouble":
        with long_double(state):
            values = compute_piece(state, piece)
    else:
        values = compute_piece(state, piece)
    out = {"omega": omega, "N": len(state.basis), "piece": piece, "arithmetic": arithmetic,
           "E": state.energy.str(25, radius=False), "values": values, "seconds": round(time.time() - t, 1)}
    ROW_DIR.mkdir(exist_ok=True)
    tag = "" if arithmetic == "longdouble" else "_double"
    (ROW_DIR / f"o{omega}_{piece}{tag}.json").write_text(json.dumps(out, indent=1) + "\n")
    return out


# ------------------------------------------------------------------------------------------------
# The stored rows, and the rule

def stored_h3(omega):
    return next(r for r in json.loads((CHECKS / "h3" / "results_23S.json").read_text())["runs"] if r["omega"] == omega)


def stored_h5(omega):
    return next(r for r in json.loads((CHECKS / "h5" / "results_h5_23S.json").read_text())["runs"] if r["omega"] == omega)


def stored_row(omega):
    return next(r for r in json.loads((HERE / "eq_23S.json").read_text())["rows"] if r["omega"] == omega)


def stored_self_checks(omega):
    """The three self-checks of 8b and the Q24 check, for a stored double-precision row."""
    h3, h5 = stored_h3(omega), stored_h5(omega)
    return {"Q7": abs(h3["quadrature"]["Q7"] - float(h3["exact"]["Q7"])),
            "T": abs(h5["values"]["T_check"] - h5["checks"]["T_exact"]),
            "Q1": abs(h5["checks"]["Q1_contact"] - h5["checks"]["Q1_exact"]),
            "Q24": abs(stored_row(omega)["Q24_check_minus_H5"])}


def load_row(omega, directory=None):
    """The pieces of a long-double row, or None if one is missing."""
    directory = pathlib.Path(directory or ROW_DIR)
    pieces = {}
    for piece in PIECES:
        path = directory / f"o{omega}_{piece}.json"
        if not path.exists():
            return None
        pieces[piece] = json.loads(path.read_text())
    return pieces


def row_values(omega, pieces):
    """E4, E_Q, the orbit-orbit value and the self-checks of a long-double row. The exact
    reductions and the energy are the stored ones of the same basis (eq_23S.operator_values)."""
    Q, E = eq.operator_values(omega)
    double = {k: float(Q[k]) for k in eq.H3_QUAD + eq.H5_QUAD}
    h3, bulk, contact, orbit = (pieces[p]["values"] for p in PIECES)
    new = {k: h3[k] for k in eq.H3_QUAD}
    new.update({k: (contact["Q4"] if k == "Q4" else bulk[k]) for k in eq.H5_QUAD})
    Q = dict(Q)
    Q.update({k: sp.Float(repr(v), 17) for k, v in new.items()})
    orbit_orbit = sp.Float(repr(orbit["orbit_orbit"]), 17)
    e4 = fm.e4_triplet_s(Q, E, orbit_orbit, charge=2)
    e_q = fm.eq_first_order(Q, E, e4, sigma=1, charge=2)
    h3s, h5s = stored_h3(omega), stored_h5(omega)
    checks = {"Q7": abs(h3["Q7"] - float(h3s["exact"]["Q7"])),
              "T": abs(bulk["T_check"] - h5s["checks"]["T_exact"]),
              "Q1": abs(contact["Q1_contact"] - h5s["checks"]["Q1_exact"]),
              "Q24": abs(orbit["Q24_check"] - bulk["Q24"])}
    return {"omega": omega, "E4": sp.N(e4, 17), "E_Q": sp.N(e_q, 17), "orbit_orbit": orbit_orbit, "checks": checks,
            "minus_double": {k: new[k] - double[k] for k in new},
            "orbit_orbit_minus_double": float(orbit_orbit - sp.Float(stored_row(omega)["orbit_orbit"], 17)),
            "seconds": {p: pieces[p]["seconds"] for p in PIECES}}


def apply_rule(directory=None):
    """The statement of the module docstring. Returns a dict with 'value' (None if no value)."""
    stored = {o: stored_row(o) for o in (CONTROL, BELOW, TOP)}
    f = lambda o, k: sp.Float(stored[o][k], 17)  # noqa: E731
    out = {"guards": {}, "value": None, "reasons": []}
    rows = {}
    for omega in (CONTROL, TOP):
        pieces = load_row(omega, directory)
        if pieces is None:
            out["reasons"].append(f"a piece of the row of Omega = {omega} is missing")
        else:
            rows[omega] = row_values(omega, pieces)
    out["rows"] = rows
    if out["reasons"]:
        return out
    control, top = rows[CONTROL], rows[TOP]
    # G1: the control against its stored row, within the stored step from Omega = 14 to 16
    for key in ("E4", "E_Q"):
        diff = abs(control[key] - f(CONTROL, key))
        limit = abs(f(BELOW, key) - f(CONTROL, key))
        out["guards"][f"G1 {key}"] = {"found": float(diff), "limit": float(limit), "holds": bool(diff <= limit)}
    # G2, G3: the self-checks of the new row, against those of the stored row of Omega = 16
    limits = stored_self_checks(BELOW)
    for key in ("Q7", "T", "Q1", "Q24"):
        name = f"G3 {key}" if key == "Q24" else f"G2 {key}"
        out["guards"][name] = {"found": top["checks"][key], "limit": limits[key],
                               "holds": bool(top["checks"][key] <= limits[key])}
    out["reasons"] = [f"guard {name} fails" for name, g in out["guards"].items() if not g["holds"]]
    if out["reasons"]:
        return out
    # the rule of run 2 (eq_23S.main): value = the largest basis; u = twice the last step + the
    # change with the quadrature order of the orbit-orbit term (the stored one)
    run2 = json.loads((HERE / "eq_23S.json").read_text())
    quad = max((abs(sp.Float(r["orbit_orbit_higher_order"], 17) - sp.Float(r["orbit_orbit"], 17))
                for r in run2["rows"] if "orbit_orbit_higher_order" in r), default=sp.Integer(0))
    Q, E = eq.operator_values(TOP)
    s_oo, s_e4 = sp.Symbol("oo"), sp.Symbol("e4")
    slope_e4 = sp.diff(fm.e4_triplet_s(Q, E, s_oo, charge=2), s_oo)
    slope_eq = sp.diff(fm.eq_first_order(Q, E, s_e4, sigma=1, charge=2), s_e4) * slope_e4
    def rule_u(below):
        u = {key: 2 * abs(top[key] - below[key]) for key in ("E4", "E_Q", "orbit_orbit")}
        u["orbit_orbit"] += quad
        u["E4"] += abs(slope_e4) * quad
        u["E_Q"] += abs(slope_eq) * quad
        return u

    u = rule_u({key: f(BELOW, key) for key in ("E4", "E_Q", "orbit_orbit")})
    out["u_statement"] = dict(u)
    # the addendum: the same rule against the long-double row of Omega = 16; u is the larger
    below = load_row(BELOW, directory)
    if below is not None:
        rows[BELOW] = row_values(BELOW, below)
        out["u_addendum"] = rule_u(rows[BELOW])
        u = {key: max(u[key], out["u_addendum"][key]) for key in u}
    mhz4 = sp.N(fm.mhz_per_unit(4), 20)
    value = {key: top[key] for key in ("E4", "E_Q", "orbit_orbit")}
    value["E4_ion_MHz"] = sp.N((top["E4"] - fm.dirac_1s_coefficient(4).subs(fm.Z, 2)) * mhz4, 17)
    u["E4_ion_MHz"] = u["E4"] * mhz4
    out["value"], out["u"] = value, u
    out["quadrature_order_term"] = quad
    return out


def assemble(directory=None, write=True):
    res = apply_rule(directory)
    lines = ["E4 and E_Q of helium 2^3S with the wave function summed in long double (task R3d, item 3). Estimates.",
             "Rule: run 2's (eq_23S.py), unchanged; statement and guards in the docstring of eq_23S_ld.py.", ""]
    stored = {o: stored_row(o) for o in (CONTROL, BELOW, TOP)}
    for omega, row in sorted(res["rows"].items()):
        lines += [f"Omega = {omega}, long double:  E4 = {sp.N(row['E4'], 16)}   E_Q = {sp.N(row['E_Q'], 16)}   orbit-orbit = {sp.N(row['orbit_orbit'], 16)}",
                  f"Omega = {omega}, stored double: E4 = {stored[omega]['E4']}   E_Q = {stored[omega]['E_Q']}   orbit-orbit = {stored[omega]['orbit_orbit']}",
                  f"   long double minus double: E4 {float(row['E4'] - sp.Float(stored[omega]['E4'], 17)):+.2e}, "
                  f"E_Q {float(row['E_Q'] - sp.Float(stored[omega]['E_Q'], 17)):+.2e}, orbit-orbit {row['orbit_orbit_minus_double']:+.2e}",
                  "   self-checks (quadrature of 1/r12, kinetic energy, Q1 at contact, Q24): "
                  + ", ".join(f"{row['checks'][k]:.1e}" for k in ("Q7", "T", "Q1", "Q24")),
                  "   largest operator changes: " + ", ".join(
                      f"{k} {v:+.1e}" for k, v in sorted(row["minus_double"].items(), key=lambda kv: -abs(kv[1]))[:5]),
                  f"   seconds: {row['seconds']}", ""]
    lines.append(f"stored row of Omega = {BELOW}: E4 = {stored[BELOW]['E4']}   E_Q = {stored[BELOW]['E_Q']}")
    lines.append("")
    for name, g in res["guards"].items():
        lines.append(f"{name}: found {g['found']:.2e}, limit {g['limit']:.2e}: {'holds' if g['holds'] else 'FAILS'}")
    stored_out = {"task": "R3d, item 3", "label": "estimates; rule of run 2 (eq_23S.py) on a long-double row of Omega = 18",
                  "guards": res["guards"], "reasons": res["reasons"],
                  "rows": {str(o): {"E4": str(r["E4"]), "E_Q": str(r["E_Q"]), "orbit_orbit": str(r["orbit_orbit"]),
                                    "checks": r["checks"], "minus_double": r["minus_double"],
                                    "orbit_orbit_minus_double": r["orbit_orbit_minus_double"], "seconds": r["seconds"]}
                           for o, r in sorted(res["rows"].items())}}
    if res["value"] is None:
        lines += ["", "NO VALUE: " + "; ".join(res["reasons"]) + ". Run 2's row stays the project's row."]
    else:
        v, u = res["value"], res["u"]
        lines += ["",
                  f"E4          = {sp.N(v['E4'], 14)}   u = {sp.N(u['E4'], 2)}",
                  f"m alpha^4 row (helium minus He+(1s), infinite mass) = {sp.N(v['E4_ion_MHz'], 12)} MHz   u = {sp.N(u['E4_ion_MHz'], 2)} MHz",
                  f"E_Q         = {sp.N(v['E_Q'], 14)}   u = {sp.N(u['E_Q'], 2)}",
                  f"orbit-orbit = {sp.N(v['orbit_orbit'], 14)}   u = {sp.N(u['orbit_orbit'], 2)}",
                  f"(u: twice the step from the row of Omega = {BELOW}, plus the orbit-orbit quadrature-order term {sp.N(res['quadrature_order_term'], 2)})"]
        keys = ("E4", "E_Q", "orbit_orbit")
        lines += ["", "u by the statement (against the stored double row of Omega = 16):   "
                  + ", ".join(f"{k} {sp.N(res['u_statement'][k], 2)}" for k in keys)]
        stored_out["u_statement"] = {k: str(sp.N(res["u_statement"][k], 3)) for k in keys}
        if "u_addendum" in res:
            lines += ["u by the addendum (against the long-double row of Omega = 16):      "
                      + ", ".join(f"{k} {sp.N(res['u_addendum'][k], 2)}" for k in keys),
                      "u reported: the larger of the two, for each quantity."]
            stored_out["u_addendum"] = {k: str(sp.N(res["u_addendum"][k], 3)) for k in keys}
        else:
            lines += ["u by the addendum: the long-double row of Omega = 16 is missing; u reported is the statement's."]
        stored_out["values"] = {k: str(x) for k, x in v.items()}
        stored_out["u"] = {k: str(sp.N(x, 3)) for k, x in u.items()}
    if all(o in res["rows"] for o in (CONTROL, BELOW, TOP)):
        r = res["rows"]
        steps = {key: [float(r[BELOW][key] - r[CONTROL][key]), float(r[TOP][key] - r[BELOW][key])]
                 for key in ("E4", "E_Q", "orbit_orbit")}
        lines += ["", "steps between the long-double rows, Omega = 14 to 16 and 16 to 18 (reported, not in the rule):"]
        lines += [f"   {key}: {a:+.2e}, {b:+.2e}" for key, (a, b) in steps.items()]
        lines += ["the same steps between the stored double rows:"]
        lines += [f"   {key}: {float(sp.Float(stored[BELOW][key], 17) - sp.Float(stored[CONTROL][key], 17)):+.2e}, "
                  f"{float(sp.Float(stored[TOP][key], 17) - sp.Float(stored[BELOW][key], 17)):+.2e}" for key in steps]
        stored_out["steps_long_double"] = steps
    if write:
        OUT_JSON.write_text(json.dumps(stored_out, indent=1) + "\n")
        OUT_TXT.write_text("\n".join(lines) + "\n")
        print("\n".join(lines))
    return stored_out, lines


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--row", type=int)
    ap.add_argument("--piece", choices=PIECES)
    ap.add_argument("--cache")
    ap.add_argument("--arithmetic", choices=["longdouble", "double"], default="longdouble")
    ap.add_argument("--assemble", action="store_true")
    args = ap.parse_args()
    if args.assemble:
        assemble()
        return
    out = run_piece(args.row, args.piece, args.cache, args.arithmetic)
    print(args.row, args.piece, args.arithmetic, out["seconds"], flush=True)


if __name__ == "__main__":
    main()
