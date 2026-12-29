#!/usr/bin/env python3
"""Task W5, run 2: the spin rows of PYP21 Table 2 for helium 2^3S, by rule SO1 (estimates).

    python helium/w5/so1_spin_rows.py rows --omega-s 10 --omega-p 6 8 10 --n 8 --out ROWS.json
    python helium/w5/so1_spin_rows.py value          # rule SO1 on helium/w5/so1_rows/*.json
    python helium/w5/so1_spin_rows.py write-terms    # derive the unit terms again (SymPy, minutes)

What is computed. PYP21 (arXiv:2103.01037v2, hea7lamb_v2.tex) Table 2 labels two of its 2^3S rows as

    3P^e:  (2/(3 pi)) sum_n <3S|Q'^i_B|n 3P^i><n 3P^j|Q^j_B|3S>/(E_0 - E_n)  =  (2/(3 pi)) <Q'_B G Q_B>
    1P^e:  (1/(3 pi)) sum_n <3S|Q'^i_C|n 1P^i><n 1P^j|Q^j_C|3S>/(E_0 - E_n)  =  (1/(3 pi)) <Q'_C G Q_C>

with G = (E_0 - H_0)^-1 (no state is excluded: 2^3S lies below every P^e state). The operators,
in units where Z = 2 and N+- = r1/r1^3 x p1 +- r2/r2^3 x p2, E-+ = r/r^3 x (p1 -+ p2), r = r1 - r2:

    Q_B  = (Z/4) N+ - (3/4) E-      Q'_B = (Z/2) N+ - E-
    Q_C  = (Z/4) N- + (1/4) E+      Q'_C = (Z/2) N-

Q_B, Q_C are R3's (P06's) operators (helium/w2/spin_second_order.py, OPERATORS). The primed ones are
the coefficients of kappa in H_B and H_C: our own derivation, stage D9 part 2a
(helium/w5/d9_kappa_breit.json, "Qprime_over_Q": 2 for the electron-nucleus parts, 4/3 for H_B's
electron-electron part, 0 for H_C's), which equals PYP21 lines 342-348 (compare_d9.py, part 4).
The factors are read from that file, not typed here.

The third spin row, 3D^e = (1/(3 pi)) <Q_D G Q_D>, needs no new computation: it is R3's
E_D = (1/3) <Q_D G Q_D> (helium/w2/ed_23S.json, R3's rule in ed_23S.py) divided by pi, with
u = u(E_D)/pi. Q_D is the same operator in P06 and PYP21 (Q_D^ij = (delta^ij/r^3 - 3 r^i r^j/r^5)/2).

Method: R3's transformed second-order sum (spin_second_order.py docstring, R3 NOTES 12c), made
bilinear. Every quantity of R3's sum is linear in the operator's two coefficients (nuclear, ee), so
each family (3P^e: sign2 = +1, sigma = +1; 1P^e: sign2 = -1, sigma = -1) is computed for two unit
operators, "N" (nuclear 1, ee 0) and "E" (nuclear 0, ee 1; with R3's electron-electron part of U
for 3P^e only, as R3 does). For unit operators c, d with f = n F, U = n u, g = (H - E) U:

    T_cd = <f_c - g_c|G|f_d - g_d> - <U_c|f_d> - <f_c|U_d> + <g_c|U_d>

which equals <f_c|G|f_d> exactly for any U (G g = -U). Then <X G Y> = sum_cd x_c y_d T_cd for
operators X, Y with coefficient vectors x, y. The diagonal form is R3's "transformed" sum, so the
same code gives R3's E_B = (2/3) <Q_B G Q_B> and E_C = (1/3) <Q_C G Q_C> back (a check, below).
<g_c|U_d> = <U_c|g_d> holds if H is symmetric on the U's; its numerical asymmetry is recorded and
the symmetric average is used.

RULE SO1 (written and pushed before any production row; the standing rule of PREREGISTRATION.md
section 2 in the form R3 used for E_B and E_C, spin_second_order_23S.py):
  - Production rows, fixed now: quadrature ea_prime.log_rule; Omega_S in {8, 10}; Omega_P in
    {6, 8, 10} (R3's P^e bases, spin_second_order.pe_basis) at order 8; and Omega_S = 10,
    Omega_P = 10 at order 6. Nothing else counts. Only the transformed sum counts; the plain sum
    is printed and never used for a value.
  - Value of each of the rows 3P^e and 1P^e: the transformed row at Omega_S = 10, Omega_P = 10,
    order 8.
  - u, added linearly: twice |step from Omega_P = 8| (Omega_S = 10, order 8); twice |step from
    Omega_S = 8| (Omega_P = 10, order 8); twice |step from order 6| (Omega_S = 10, Omega_P = 10);
    the noise term (the largest |change| of the row, in three draws, when each component of both
    right-hand sides b_F - b_g of the value's basis is multiplied by 1 + 1e-12 x (standard normal),
    fixed seed); and half the |asymmetry| <g_c|U_d> - <g_d|U_c> of the value's row.
  - Checks; if one fails, the rule gives no value for that row:
    (1) the diagonal rows of the same run (E_B, E_C) equal R3's stored rows
        (helium/w2/spin_second_order_23S.json) at the same Omega_S, Omega_P and order to 1e-9 (they
        are the same sums; only the order of summation differs);
    (2) at fixed Omega_S and order, the plain diagonal sums <Q G Q> and <Q' G Q'> fall with
        Omega_P (second-order energies of fixed functions in nested bases);
    (3) Cauchy-Schwarz for the transformed forms: T(Q',Q)^2 <= T(Q,Q) T(Q',Q') (G is negative
        definite on P^e states);
    (4) the noise term and the half asymmetry are each below 1 % of |value| (so that a basis whose
        rounding or symmetry is out of control gives no value).
  - The derived formula (helium/w5/d9_spin_traces.py, NOTES 10c) needs, for E_SE^sec, the term
    (1/pi)[(2/3)<Q'_B G Q_B> + (1/3)<Q'_C G Q_C> + (1/3)<Q'_D G Q_D>] with Q'_D = 2 Q_D; that is
    rows 3P^e + 1P^e + 2 x 3D^e when each row is the sum its label states. The value step prints it
    with u added linearly.
A rule that gives no value is not changed afterwards; a new rule would say which rows it knew.

Not blind: the printed rows (-0.003868, -0.000195, -0.001225) and C0's question M3 were known when
this rule was written; so was the arithmetic that R3's E_D/pi equals the printed 3D^e row to its
digits (noticed while planning, before this file existed; NOTES 11). The comparison is a separate
script (compare_so1.py), written and run after this rule's values are pushed.
Everything here is an **estimate** (double-precision quadrature; convergence with the basis).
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
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w2"))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
import pe_states as pe  # noqa: E402
import spin_second_order as sso  # noqa: E402
from states import solve_state  # noqa: E402

Z = sp.Integer(2)
TERMS_FILE = HERE / "so1_terms.json"
ROWS_DIR = HERE / "so1_rows"
VALUE_FILE = HERE / "so1_value.json"
R3_ROWS = ROOT / "helium" / "w2" / "spin_second_order_23S.json"
R3_ED = ROOT / "helium" / "w2" / "ed_23S.json"
KAPPA_FILE = HERE / "d9_kappa_breit.json"

# Production rows of rule SO1 (Omega_S, Omega_P, order)
PRODUCTION = [(8, 6, 8), (8, 8, 8), (8, 10, 8), (10, 6, 8), (10, 8, 8), (10, 10, 8), (10, 10, 6)]
VALUE_BASIS = (10, 10, 8)
NOISE_EPS = 1e-12
NOISE_DRAWS = 3
NOISE_SEED = 20261229

# The two families of intermediate states, with R3's conventions (spin_second_order.OPERATORS)
FAMILIES = {
    "3Pe": {"sign2": 1, "sigma": 1, "ee_transform": True},
    "1Pe": {"sign2": -1, "sigma": -1, "ee_transform": False},
}
UNITS = ("N", "E")


def _unit_spec(family, unit):
    fam = FAMILIES[family]
    return {"nuclear": sp.Integer(1 if unit == "N" else 0), "sign2": fam["sign2"],
            "ee": sp.Integer(1 if unit == "E" else 0), "sigma": fam["sigma"], "weight": sp.Integer(1),
            "ee_transform": fam["ee_transform"] and unit == "E"}


def operator_vectors():
    """Coefficient vectors (N, E) of Q_B, Q'_B (family 3Pe) and Q_C, Q'_C (family 1Pe). Q from R3's
    OPERATORS; Q' = the kappa coefficient, from our D9 part 2a ratios Q'/Q (d9_kappa_breit.json)."""
    ratios = json.loads(KAPPA_FILE.read_text())["Qprime_over_Q"]
    en = sp.Rational(ratios["electron-nucleus (H_B and H_C)"])
    b_ee = sp.Rational(ratios["H_B electron-electron"])
    c_ee = sp.Rational(ratios["H_C electron-electron"])
    B, C = sso.OPERATORS["B"], sso.OPERATORS["C"]
    return {
        "Q_B": ("3Pe", (B["nuclear"], B["ee"])),
        "Q'_B": ("3Pe", (en * B["nuclear"], b_ee * B["ee"])),
        "Q_C": ("1Pe", (C["nuclear"], C["ee"])),
        "Q'_C": ("1Pe", (en * C["nuclear"], c_ee * C["ee"])),
    }


# The rows: (name, family, left operator, right operator, weight)
ROWS = [
    ("3Pe row", "3Pe", "Q'_B", "Q_B", sp.Rational(2, 3) / sp.pi),
    ("1Pe row", "1Pe", "Q'_C", "Q_C", sp.Rational(1, 3) / sp.pi),
    ("E_B check", "3Pe", "Q_B", "Q_B", sp.Rational(2, 3)),
    ("E_C check", "1Pe", "Q_C", "Q_C", sp.Rational(1, 3)),
    ("Q'_B diagonal", "3Pe", "Q'_B", "Q'_B", sp.Integer(1)),
    ("Q'_C diagonal", "1Pe", "Q'_C", "Q'_C", sp.Integer(1)),
]


# ---------------------------------------------------------------------------------------------
# Terms


def derive_unit_terms(family, unit):
    """R3's derive_scalar_terms for a unit operator (registered under a temporary name)."""
    name = f"W5_{family}_{unit}"
    sso.OPERATORS[name] = _unit_spec(family, unit)
    try:
        return sso.derive_scalar_terms(name)
    finally:
        del sso.OPERATORS[name]


def write_terms():
    data = {"label": "W5 so1_spin_rows.py: R3's derive_scalar_terms for unit operators (N: nuclear 1, ee 0; E: nuclear 0, "
                     "ee 1) of the families 3Pe (sign2 +1) and 1Pe (sign2 -1); coefficient, powers of r1, r2, r12, "
                     "power of 1/(r1^2 + r2^2)",
            "terms": {}}
    for family in FAMILIES:
        for unit in UNITS:
            t0 = time.time()
            terms = derive_unit_terms(family, unit)
            data["terms"][f"{family}_{unit}"] = {key: [[str(c), p, q, s, m] for c, p, q, s, m in rows]
                                                 for key, rows in terms.items()}
            print(f"  {family} {unit}: {time.time() - t0:.0f} s", flush=True)
    TERMS_FILE.write_text(json.dumps(data, indent=1) + "\n")


def unit_terms(family, unit):
    stored = json.loads(TERMS_FILE.read_text())["terms"][f"{family}_{unit}"]
    names = {str(v): v for v in (sso._A, sso._B, sso._C, sso._AL, sso._BE)}
    out = {key: tuple((sp.sympify(c, locals=names), p, q, s, m) for c, p, q, s, m in rows)
           for key, rows in stored.items()}
    for key in ("F", "u", "g0"):
        out.setdefault(key, ())
    return out


# ---------------------------------------------------------------------------------------------
# Numerics


def _combine(psi, vals, terms, a1, a2, a12):
    if not terms:
        return np.zeros(a1.size)
    return sso.Primitives.combine(vals, *psi.weights(terms), a1, a2, a12)


def integrals(state, omega_p, n, chunk=20000):
    """Per family: vectors b_F[c], b_g[c] over the P^e basis at omega_p, and the scalars
    Fu[c][d] = int n.n F_c u_d and gu[c][d] = int n.n g_c u_d, all divided by 2 pi^2."""
    x = [float(v.mid()) for v in state.x]
    psi = sso.Primitives.of_state(state.basis, x, -1)                    # 2^3S: phi - phi(swapped)
    energy = float(state.energy.mid())
    r1, r2, r12, w = sso.quadrature_rule("log", n)
    prep = {}
    for family, fam in FAMILIES.items():
        basis = sso.pe_basis(omega_p, fam["sigma"])
        terms = {c: unit_terms(family, c) for c in UNITS}
        prep[family] = {"terms": terms, "basis_list": basis,
                        "basis": sso.Primitives.of_state(basis, np.ones(len(basis)), fam["sigma"]),
                        "sigma": fam["sigma"],
                        "bF": {c: np.zeros(len(basis)) for c in UNITS}, "bg": {c: np.zeros(len(basis)) for c in UNITS},
                        "Fu": np.zeros((2, 2)), "gu": np.zeros((2, 2))}
    for s0 in range(0, r1.size, chunk):
        sl = slice(s0, s0 + chunk)
        a1, a2, a12 = r1[sl], r2[sl], r12[sl]
        vals = psi.values(a1, a2, a12)
        wn = w[sl] * sso.n_squared(a1, a2, a12)
        for family, d in prep.items():
            F, U, G = {}, {}, {}
            for c in UNITS:
                t = d["terms"][c]
                F[c] = _combine(psi, vals, t["F"], a1, a2, a12)
                U[c] = _combine(psi, vals, t["u"], a1, a2, a12)
                G[c] = _combine(psi, vals, t["g0"], a1, a2, a12) - energy * U[c]
            pv = d["basis"].values(a1, a2, a12)
            pv = pv[:, 0::2] + d["sigma"] * pv[:, 1::2]                    # phi + sigma phi(swapped)
            for i, c in enumerate(UNITS):
                d["bF"][c] += pv.T @ (wn * F[c])
                d["bg"][c] += pv.T @ (wn * G[c])
                for j, e in enumerate(UNITS):
                    d["Fu"][i, j] += float(np.sum(wn * F[c] * U[e]))
                    d["gu"][i, j] += float(np.sum(wn * G[c] * U[e]))
    scale = 1 / (2 * math.pi**2)
    for d in prep.values():
        for c in UNITS:
            d["bF"][c] *= scale
            d["bg"][c] *= scale
        d["Fu"] *= scale
        d["gu"] *= scale
    return prep


def _sub_indices(basis_big, omega_p):
    return [i for i, f in enumerate(basis_big) if f.a + f.b + f.c <= omega_p]


_MATRICES = {}


def matrices(family, omega_p):
    """(basis, S, H) of the P^e basis at omega_p, exact (fmpq_mat); built once per process."""
    key = (family, omega_p)
    if key not in _MATRICES:
        basis = sso.pe_basis(omega_p, FAMILIES[family]["sigma"])
        S, T, V, W = pe.build_components_pe(basis, FAMILIES[family]["sigma"])
        _MATRICES[key] = (basis, S, T - 2 * V + W)
    return _MATRICES[key]


def sub_matrices(family, omega_p, omega_top):
    """(basis, S, H) at omega_p as the sub-matrices of those at omega_top (the basis is nested)."""
    big, S, H = matrices(family, omega_top)
    idx = _sub_indices(big, omega_p)
    small = sso.pe_basis(omega_p, FAMILIES[family]["sigma"])
    key = lambda f: (f.a, f.b, f.c, f.alpha, f.beta)  # noqa: E731
    if [key(f) for f in small] != [key(big[i]) for i in idx]:
        raise RuntimeError("the smaller P^e basis is not a sub-list of the larger one")
    if omega_p == omega_top:
        return small, S, H, idx
    return small, _submatrix(S, idx), _submatrix(H, idx), idx


def bilinear_forms(S, H, energy, lefts, rights, prec=512):
    """The matrix P[i, j] = lefts[i]^T (E S - H)^-1 rights[j], all in arb (one factorization);
    returned as floats (midpoints)."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        n = len(rights[0])

        def mat(cols):
            M = flint.arb_mat(n, len(cols))
            for j, col in enumerate(cols):
                for i, v in enumerate(col):
                    M[i, j] = flint.arb(float(v))
            return M

        X = (flint.arb_mat(S) * energy - flint.arb_mat(H)).solve(mat(rights))
        P = mat(lefts).transpose() * X
        return np.array([[float(P[i, j].mid()) for j in range(len(rights))] for i in range(len(lefts))])
    finally:
        flint.ctx.prec = old


def _submatrix(M, idx):
    out = flint.fmpq_mat(len(idx), len(idx))
    for a, i in enumerate(idx):
        for b, j in enumerate(idx):
            out[a, b] = M[i, j]
    return out


def rows_for(state, omega_ps, n, log=print):
    """Rows of every entry of ROWS for one state, every omega_p in omega_ps, one quadrature order."""
    t0 = time.time()
    top = max(omega_ps)
    prep = integrals(state, top, n)
    t1 = time.time()
    log(f"  Omega_S = {state.omega}, order {n}: quadrature {t1 - t0:.0f} s")
    s = float(state.s.mid())
    ops = operator_vectors()
    out = []
    for omega_p in sorted(omega_ps):
        for family, d in prep.items():
            basis, S, H, idx = sub_matrices(family, omega_p, top)
            bF = {c: d["bF"][c][idx] for c in UNITS}
            r = {c: (d["bF"][c] - d["bg"][c])[idx] for c in UNITS}
            # the family's table row: both right-hand sides perturbed for the noise term
            name, _, left, right, weight = next(x for x in ROWS if x[1] == family and x[0].endswith("row"))
            xl = np.array([float(v) for v in ops[left][1]])
            xr = np.array([float(v) for v in ops[right][1]])
            rl = xl[0] * r["N"] + xl[1] * r["E"]
            rr = xr[0] * r["N"] + xr[1] * r["E"]
            rng = np.random.default_rng(NOISE_SEED + omega_p)
            noisy = [(rl * (1 + NOISE_EPS * rng.standard_normal(rl.size)),
                      rr * (1 + NOISE_EPS * rng.standard_normal(rr.size))) for _ in range(NOISE_DRAWS)]
            vecs = [bF["N"], bF["E"], r["N"], r["E"]]
            P = bilinear_forms(S, H, state.energy, vecs + [a for a, _ in noisy], vecs + [b for _, b in noisy])
            plain = P[0:2, 0:2] / s
            smooth = P[2:4, 2:4] / s
            base = float(xl @ smooth @ xr)                                  # rl^T (E S - H)^-1 rr / s
            changes = [float(P[4 + k, 4 + k] / s - base) for k in range(NOISE_DRAWS)]
            Fu, gu = d["Fu"] / s, d["gu"] / s
            gsym = (gu + gu.T) / 2
            T = smooth - Fu.T - Fu + gsym
            for rname, rfam, lft, rgt, wgt in ROWS:
                if rfam != family:
                    continue
                xa = np.array([float(v) for v in ops[lft][1]])
                xb = np.array([float(v) for v in ops[rgt][1]])
                wf = float(wgt)
                row = {"row": rname, "left": lft, "right": rgt, "weight": str(wgt),
                       "omega_S": state.omega, "omega_P": omega_p, "N_P": len(idx), "quadrature_n": n, "rule": "log",
                       "plain": wf * float(xa @ plain @ xb),
                       "transformed": wf * float(xa @ T @ xb),
                       "second_order_part": wf * float(xa @ smooth @ xb),
                       "minus_fU_terms": -wf * float(xa @ (Fu.T + Fu) @ xb),
                       "gU_term": wf * float(xa @ gsym @ xb),
                       "gU_half_asymmetry": wf * float(abs(xa @ (gu - gu.T) @ xb)) / 2}
                if rname == name:
                    row["noise_changes"] = [wf * c for c in changes]
                    row["noise_eps"] = NOISE_EPS
                out.append(row)
                log(f"    Omega_P = {omega_p} {family} (N_P = {len(idx)}): {rname} transformed {row['transformed']:.12f}, "
                    f"plain {row['plain']:.12f}")
    log(f"  ({time.time() - t1:.0f} s matrices and solves)")
    for row in out:
        row["seconds_total"] = round(time.time() - t0)
    return out


# ---------------------------------------------------------------------------------------------
# Rule SO1


def load_rows():
    rows = []
    for path in sorted(ROWS_DIR.glob("*.json")):
        rows += json.loads(path.read_text())["rows"]
    return rows


def _get(rows, name, omega_s, omega_p, n):
    hits = [r for r in rows if (r["row"], r["omega_S"], r["omega_P"], r["quadrature_n"]) == (name, omega_s, omega_p, n)]
    if len(hits) > 1:
        vals = {round(h["transformed"], 15) for h in hits}
        if len(vals) > 1:
            raise RuntimeError(f"two different stored rows for {name} {omega_s} {omega_p} {n}")
    return hits[0] if hits else None


def apply_rule(rows, log=print):
    """Rule SO1 (module docstring). Returns {row: {...}} and the list of check results."""
    r3 = {name: json.loads(R3_ROWS.read_text())["rows"][name] for name in ("B", "C")}
    results, checks = {}, []
    missing = [(name, *key) for key in PRODUCTION for name, *_ in ROWS if _get(rows, name, *key) is None]
    if missing:
        return None, [f"missing production rows: {missing}"]
    # check 1: diagonal rows equal R3's stored rows
    for name, r3name in (("E_B check", "B"), ("E_C check", "C")):
        for (os_, op, n) in PRODUCTION:
            mine = _get(rows, name, os_, op, n)
            theirs = [x for x in r3[r3name] if (x["omega_S"], x["omega_P"], x["quadrature_n"], x["rule"]) == (os_, op, n, "log")]
            if not theirs:
                checks.append(f"check 1 {name} ({os_}, {op}, {n}): no R3 row at this basis (not tested)")
                continue
            diff = mine["transformed"] - float(theirs[0]["transformed"])
            ok = abs(diff) <= 1e-9
            checks.append(f"check 1 {name} ({os_}, {op}, {n}): ours - R3's = {diff:+.2e} {'ok' if ok else 'FAILS'}")
            if not ok:
                results["fail"] = True
    # check 2: plain diagonal sums fall with Omega_P
    for name in ("E_B check", "E_C check", "Q'_B diagonal", "Q'_C diagonal"):
        for os_ in (8, 10):
            p = [_get(rows, name, os_, op, 8)["plain"] for op in (6, 8, 10)]
            ok = p[0] > p[1] > p[2]
            checks.append(f"check 2 {name} Omega_S = {os_}: plain {p[0]:.9f} > {p[1]:.9f} > {p[2]:.9f} {'ok' if ok else 'FAILS'}")
            if not ok:
                results["fail"] = True
    for name, family, left, right, weight in ROWS[:2]:
        wf = float(weight)
        v = _get(rows, name, *VALUE_BASIS)
        dq = _get(rows, f"{'E_B' if family == '3Pe' else 'E_C'} check", *VALUE_BASIS)
        dp = _get(rows, f"Q'_{'B' if family == '3Pe' else 'C'} diagonal", *VALUE_BASIS)
        # check 3: Cauchy-Schwarz on the unweighted forms
        tqq = dq["transformed"] / float([x for x in ROWS if x[0] == dq["row"]][0][4])
        tpp = dp["transformed"]
        tpq = v["transformed"] / wf
        ok3 = tpq**2 <= tqq * tpp
        step_p = v["transformed"] - _get(rows, name, 10, 8, 8)["transformed"]
        step_s = v["transformed"] - _get(rows, name, 8, 10, 8)["transformed"]
        step_n = v["transformed"] - _get(rows, name, 10, 10, 6)["transformed"]
        noise = max(abs(c) for c in v["noise_changes"])
        asym = v["gU_half_asymmetry"]
        ok4 = noise < 0.01 * abs(v["transformed"]) and asym < 0.01 * abs(v["transformed"])
        u = 2 * abs(step_p) + 2 * abs(step_s) + 2 * abs(step_n) + noise + asym
        checks.append(f"check 3 {name}: T(Q',Q)^2 = {tpq**2:.6e} <= T(Q,Q) T(Q',Q') = {tqq * tpp:.6e} {'ok' if ok3 else 'FAILS'}")
        checks.append(f"check 4 {name}: noise {noise:.2e}, half asymmetry {asym:.2e}, 1 % of |value| "
                      f"{0.01 * abs(v['transformed']):.2e} {'ok' if ok4 else 'FAILS'}")
        ok = ok3 and ok4 and not results.get("fail")
        results[name] = {"value": v["transformed"] if ok else None, "u": u if ok else None,
                         "value_if_checks_ignored": v["transformed"], "u_if_checks_ignored": u,
                         "step_omega_p": step_p, "step_omega_s": step_s, "step_order": step_n,
                         "noise": noise, "half_asymmetry": asym, "plain_at_value_basis": v["plain"],
                         "checks_pass": ok}
    ed = json.loads(R3_ED.read_text())
    e_d, u_d = float(ed["values"]["E_D"]), float(ed["u"]["E_D"])
    results["3De row"] = {"value": e_d / math.pi, "u": u_d / math.pi,
                          "from": "R3's E_D = (1/3)<Q_D G Q_D> (helium/w2/ed_23S.json), divided by pi"}
    results.pop("fail", None)
    if all(results[k].get("value") is not None for k in ("3Pe row", "1Pe row", "3De row")):
        term = results["3Pe row"]["value"] + results["1Pe row"]["value"] + 2 * results["3De row"]["value"]
        uterm = results["3Pe row"]["u"] + results["1Pe row"]["u"] + 2 * results["3De row"]["u"]
        results["spin part of E_SE^sec (derived formula)"] = {
            "value": term, "u": uterm,
            "formula": "(1/pi)[(2/3)<Q'_B G Q_B> + (1/3)<Q'_C G Q_C> + (1/3)<Q'_D G Q_D>], Q'_D = 2 Q_D: "
                       "3Pe row + 1Pe row + 2 x 3De row"}
    return results, checks


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    pr = sub.add_parser("rows")
    pr.add_argument("--omega-s", type=int, required=True)
    pr.add_argument("--omega-p", type=int, nargs="+", required=True)
    pr.add_argument("--n", type=int, default=8)
    pr.add_argument("--out", required=True)
    sub.add_parser("value")
    sub.add_parser("write-terms")
    args = ap.parse_args()
    if args.cmd == "write-terms":
        write_terms()
        return
    if args.cmd == "rows":
        t0 = time.time()
        state = solve_state("2^3S", args.omega_s)
        print(f"  state Omega_S = {args.omega_s}: {time.time() - t0:.0f} s, E = {float(state.energy.mid()):.15f}", flush=True)
        rows = rows_for(state, args.omega_p, args.n, log=lambda m: print(m, flush=True))
        pathlib.Path(args.out).write_text(json.dumps({
            "label": "W5 rule SO1 rows, helium 2^3S: transformed second-order sums over 3P^e and 1P^e states "
                     "(estimates; reproduced by so1_spin_rows.py rows with omega_S, omega_P and quadrature_n)",
            "rows": rows}, indent=1) + "\n")
        return
    results, checks = apply_rule(load_rows())
    for c in checks:
        print(c)
    if results is None:
        print("rule SO1 gives no value (rows missing)")
        return
    for k, v in results.items():
        print(f"{k}: " + ", ".join(f"{a} = {b}" for a, b in v.items()))
    VALUE_FILE.write_text(json.dumps({"label": "W5 rule SO1 (so1_spin_rows.py docstring): the spin rows of PYP21 Table 2 "
                                               "for 2^3S as their labels state, in alpha^7 m (estimates)",
                                      "results": results, "checks": checks}, indent=1) + "\n")


if __name__ == "__main__":
    main()
