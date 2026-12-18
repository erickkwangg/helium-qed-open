#!/usr/bin/env python3
"""Task H5, run 3: Q40 = p1^2 p2^2 P^2 and Q41 of the 2^3P state (exploratory, DEVIATIONS.md D-003).

    python helium/checks/h5/solve_cache.py --state 2^3P --omegas 8 10 12 --cache DIR
    python helium/checks/h5/q40_q41_p.py --omegas 8 10 --cache DIR --out ROWS_A    # rows (in parallel if wished)
    python helium/checks/h5/q40_q41_p.py --omegas 12 --cache DIR --out ROWS_B
    python helium/checks/h5/q40_q41_p.py --assemble ROWS_A ROWS_B      # -> q40_q41_23P.json, the rule applied

The operators are PYP16's (arXiv:1610.04060v1, herecoil.tex) as task R3 run 16 used them for 2^3S
(helium/w2/recoil_e6_vi.py, whose docstring gives the reasoning): P = p1 + p2,
    Q40 = <p1^2 p2^2 P^2> = sum_k int (D_k lap1 psi)(D_k lap2 psi) / int psi^2,  D_k = d/dx1_k + d/dx2_k,
    Q41 = <P^2 p1^i (r^i r^j + delta^ij r^2)/r^3 p2^j>
        = sum_k int (d1_i D_k psi) (delta_ij + rhat_i rhat_j)/r (d2_j D_k psi) / int psi^2,
summed over the three components m of the P state (numerator and norm alike; the sum is rotation
invariant, so the triangle quadrature of the S states applies). Q41 needs the Hessian only, and
recoil_e6_vi.cartesian_pass already takes P states (hessian.cartesian_derivatives does), so it is
reused unchanged. Q40 needs a third derivative; recoil_e6_vi.laplacian_pass is written for S
states only. This file adds the P-state form.

P-state Laplacians. psi_m = x1_m F(u) - x2_m G(u), u = (r1, r2, r12), G(r1, r2, r12) = F(r2, r1, r12)
(pstate.py). With d_{1m} F = F_1 x1_m/r1 + F_c (x1_m - x2_m)/r12 (c stands for r12) and
lap1 (x1_m F) = x1_m lap1 F + 2 d_{1m} F, lap1 (x2_m G) = x2_m lap1 G, and the same with 1 <-> 2:
    A_m = lap1 psi_m = x1_m a + x2_m b,   a = lap1 F + 2 F_1/r1 + 2 F_c/r12,   b = -2 F_c/r12 - lap1 G,
    B_m = lap2 psi_m = x1_m c + x2_m d,   c = lap2 F + 2 G_c/r12,   d = -(lap2 G + 2 G_2/r2 + 2 G_c/r12),
where a, b, c, d are again functions of the triangle (Laurent tables times exponentials, built with
recoil_e6_vi.laplacians). Since D_k x1_m = D_k x2_m = delta_km and D_k g(u) = g_1 r1hat_k + g_2 r2hat_k
(r12 does not change when both electrons move; g_1, g_2 partials at fixed r12),
    D_k A_m = delta_km (a + b) + x1_m (a_1 r1hat_k + a_2 r2hat_k) + x2_m (b_1 r1hat_k + b_2 r2hat_k),
and likewise D_k B_m. These are contracted numerically at each point in quadrature.frame.
No delta function arises, for the reason given for S states: psi vanishes at r12 = 0, lap1 of a
Kato cusp gives 1/r1 and not a delta, and D_k of it 1/r1^2, which is integrable.

Checks without a reference value, stored in every row:
- the norm of both passes against the exact 2 pi^2 x^T S x (per component);
- Q27 = <p1^2 p2^2> by the Laplacian tables (sum_m A_m B_m) and by the Hessian's traces (cartesian
  pass), against H5's stored 2^3P value of the same basis (results_h5_23P.json, order 10);
- <p1^4 + p2^4> by both routes (sum_m A_m^2 + B_m^2 and the traces), reported;
- tests/test_h5_q40_q41_p.py checks a, b, c, d and D_k A_m, D_k B_m at a point against SymPy
  derivatives of psi_m in Cartesian coordinates (a small basis, exact derivatives).

RULE, fixed and pushed before any row of Q40 or Q41 of 2^3P was computed (run 3, 2026-12-18).
Seen before this was written: earlier H5 runs read PYP21 Table 4 in full (its Q40 and Q41 of 2^3P
stand in assemble_h5_output.txt beside "not computed"); in this run the agent had not opened Table 4
or that file. Read in this run: R3 run 16's rule and docstring, H5's stored 2^3P Q27 of Omega = 10
and 12, REPORT.md (which prints 2^3S's Q40, Q41 and Table 4's, not 2^3P's). No number of this
script had been computed. The rule is R3 run 16's rule for Q40 and Q41, unchanged:
- Rows: Omega = 8, 10, 12 of 2^3P (330, 572, 910 functions), quadrature.symmetric_rule, rmax = 90.
  At Omega = 12 orders 10 and 8; at Omega = 8 and 10 order 10.
- Value: the row of Omega = 12 at order 10. u = 2 |Q(12) - Q(10)| + |order 10 - order 8 at Omega = 12|.
- No value if a row of Omega = 10 or 12 is missing; or, at Omega = 12, order 10: the norm of either
  pass is off by more than 1e-8 (relative), or Q27 by either route differs from H5's stored value
  of Omega = 12 by more than 1e-9.
- Compared after our number is pushed: Q40 and Q41 against PYP21 Table 4 (assemble_h5.py, which
  applies PREREGISTRATION.md section 2 as for every other Table 4 row).
All values are estimates (double-precision quadrature of a finite variational function).
"""

import argparse
import datetime
import json
import math
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
sys.path.insert(0, str(ROOT / "helium" / "w2"))
import quadrature as qd  # noqa: E402
from hessian import _derive  # noqa: E402
from recoil_e6_vi import _combine, cartesian_pass, laplacians  # noqa: E402

COLUMNS = ("F", "G", "a", "b", "c", "d", "a1", "a2", "b1", "b2", "c1", "c2", "d1", "d2")
OUT_JSON = HERE / "q40_q41_23P.json"
OMEGAS = (8, 10, 12)
ORDERS = {"high": 10, "low": 8}


def group_tables(table, al, be, role):
    """Contributions of one exponent group to the columns. role 'F': the table is F (exponents al,
    be); role 'G': the table is G = F swapped (exponents already swapped)."""
    d = lambda p, v: _derive(p, v, al, be)      # noqa: E731
    lap1, lap2 = laplacians(table, al, be)
    t1, t2, tc = d(table, "1"), d(table, "2"), d(table, "12")
    z = (0, 0, 0)
    out = {k: {} for k in ("F", "G", "a", "b", "c", "d")}
    if role == "F":
        out["F"] = dict(table)
        out["a"] = _combine((1, z, lap1), (2, (-1, 0, 0), t1), (2, (0, 0, -1), tc))
        out["b"] = _combine((-2, (0, 0, -1), tc))
        out["c"] = dict(lap2)
    else:
        out["G"] = dict(table)
        out["b"] = _combine((-1, z, lap1))
        out["c"] = _combine((2, (0, 0, -1), tc))
        out["d"] = _combine((-1, z, lap2), (-2, (0, -1, 0), t2), (-2, (0, 0, -1), tc))
    for k in ("a", "b", "c", "d"):
        out[k + "1"] = d(out[k], "1")
        out[k + "2"] = d(out[k], "2")
    return out


class PLaplacianTables:
    """F, G, a, b, c, d and the r1, r2 partials (fixed r12) of a, b, c, d at given points."""

    def __init__(self, coefficients):
        self.groups = []
        for (alpha, beta), table in coefficients.items():
            al, be = float(alpha), float(beta)
            swapped = {(b, a, c): x for (a, b, c), x in table.items()}
            for a_, b_, f, role in ((al, be, dict(table), "F"), (be, al, swapped, "G")):
                tables = group_tables(f, a_, b_, role)
                mons = sorted(set().union(*[set(p) for p in tables.values()]))
                index = {m: k for k, m in enumerate(mons)}
                C = np.zeros((len(mons), len(COLUMNS)))
                for j, name in enumerate(COLUMNS):
                    for m, x in tables[name].items():
                        C[index[m], j] += x
                self.groups.append((a_, b_, np.array(mons, dtype=int), C))

    def __call__(self, r1, r2, r12):
        out = np.zeros((r1.size, len(COLUMNS)))
        for al, be, powers, C in self.groups:
            lo, hi = powers.min(axis=0), powers.max(axis=0)
            p1 = r1[:, None] ** np.arange(lo[0], hi[0] + 1, dtype=float)
            p2 = r2[:, None] ** np.arange(lo[1], hi[1] + 1, dtype=float)
            p12 = r12[:, None] ** np.arange(lo[2], hi[2] + 1, dtype=float)
            mon = p1[:, powers[:, 0] - lo[0]] * p2[:, powers[:, 1] - lo[1]] * p12[:, powers[:, 2] - lo[2]]
            out += (mon @ C) * np.exp(-al * r1 - be * r2)[:, None]
        return out


def cartesian_fields(v, r1, r2, r12):
    """psi (n, m), A, B (n, m) and D_k A, D_k B (n, m, k) from the table columns."""
    col = {name: v[:, j] for j, name in enumerate(COLUMNS)}
    v1, v2, _ = qd.frame(r1, r2, r12)
    u1, u2 = v1 / r1[:, None], v2 / r2[:, None]
    eye = np.eye(3)[None]
    psi = v1 * col["F"][:, None] - v2 * col["G"][:, None]
    out = {"psi": psi}
    for name, (p, q) in (("A", ("a", "b")), ("B", ("c", "d"))):
        out[name] = v1 * col[p][:, None] + v2 * col[q][:, None]
        dp = col[p + "1"][:, None] * u1 + col[p + "2"][:, None] * u2     # D_k p, (n, k)
        dq = col[q + "1"][:, None] * u1 + col[q + "2"][:, None] * u2
        out["D" + name] = ((col[p] + col[q])[:, None, None] * eye
                           + v1[:, :, None] * dp[:, None, :] + v2[:, :, None] * dq[:, None, :])
    return out


def laplacian_pass_p(state, n, rmax=90.0, chunk=4000):
    """Q40, Q27 and <p1^4 + p2^4> of a P state by the tables, on the symmetric rule."""
    if state.sym != "P":
        raise ValueError("this pass is written for P states")
    ev = PLaplacianTables(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n, rmax)
    sums = {"norm": 0.0, "Q40": 0.0, "Q27": 0.0, "P4": 0.0}
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        f = cartesian_fields(ev(r1[sl], r2[sl], r[sl]), r1[sl], r2[sl], r[sl])
        ww = w[sl]
        sums["norm"] += float(np.sum(ww * (f["psi"] ** 2).sum(1)))
        sums["Q40"] += float(np.sum(ww * np.einsum("nmk,nmk->n", f["DA"], f["DB"])))
        sums["Q27"] += float(np.sum(ww * (f["A"] * f["B"]).sum(1)))
        sums["P4"] += float(np.sum(ww * (f["A"] ** 2 + f["B"] ** 2).sum(1)))
    norm = sums.pop("norm")
    out = {k: v / norm for k, v in sums.items()}
    out["norm_quadrature"] = norm / 3
    return out


def _strings(d):
    return {k: repr(float(v)) for k, v in d.items()}


def compute_row(st, orders, log=print):
    t = time.time()
    row = {"omega": st.omega, "N": len(st.basis), "norm_exact": repr(2 * math.pi**2 * float(st.s.mid())),
           "laplacian": {}, "cartesian": {}}
    for n in orders:
        row["laplacian"][str(n)] = _strings(laplacian_pass_p(st, n))
        log(f"  Omega = {st.omega}, order {n}: laplacian {time.time() - t:.0f} s")
        row["cartesian"][str(n)] = _strings(cartesian_pass(st, n))
        log(f"  Omega = {st.omega}, order {n}: cartesian {time.time() - t:.0f} s")
    row["seconds"] = round(time.time() - t, 1)
    return row


def apply_rule(rows, h5_rows):
    """Value, u and guards by the rule of the docstring. rows: {omega: row}."""
    hi, lo = str(ORDERS["high"]), str(ORDERS["low"])
    if 10 not in rows or 12 not in rows:
        return {"value": None, "reason": "a row of Omega = 10 or 12 is missing"}
    r12, r10 = rows[12], rows[10]
    q = {"Q40": lambda r, n: float(r["laplacian"][n]["Q40"]), "Q41": lambda r, n: float(r["cartesian"][n]["Q41"])}
    norm_exact = float(r12["norm_exact"])
    guards = {
        "norm_laplacian": float(r12["laplacian"][hi]["norm_quadrature"]) / norm_exact - 1,
        "norm_cartesian": float(r12["cartesian"][hi]["norm_quadrature"]) / norm_exact - 1,
        "Q27_laplacian_minus_h5": float(r12["laplacian"][hi]["Q27"]) - h5_rows[12],
        "Q27_cartesian_minus_h5": float(r12["cartesian"][hi]["Q27"]) - h5_rows[12],
    }
    ok = (abs(guards["norm_laplacian"]) <= 1e-8 and abs(guards["norm_cartesian"]) <= 1e-8
          and abs(guards["Q27_laplacian_minus_h5"]) <= 1e-9 and abs(guards["Q27_cartesian_minus_h5"]) <= 1e-9)
    out = {"guards": guards, "guards_hold": ok, "values": {}, "u": {}, "parts": {}}
    for op, get in q.items():
        v12, v10, v12lo = get(r12, hi), get(r10, hi), get(r12, lo)
        basis, quad = 2 * abs(v12 - v10), abs(v12 - v12lo)
        out["parts"][op] = {"basis": basis, "quadrature": quad}
        if ok:
            out["values"][op] = v12
            out["u"][op] = basis + quad
    if not ok:
        out["reason"] = "a guard fails: no value"
    out["reported"] = {"P4_laplacian": float(r12["laplacian"][hi]["P4"]), "P4_cartesian": float(r12["cartesian"][hi]["P4"])}
    return out


def main():
    from states import load_cached_state
    ap = argparse.ArgumentParser()
    ap.add_argument("--omegas", type=int, nargs="+", default=list(OMEGAS))
    ap.add_argument("--cache")
    ap.add_argument("--out", default=str(OUT_JSON), help="rows file (parallel runs write separate files)")
    ap.add_argument("--assemble", nargs="*", help="merge these rows files into q40_q41_23P.json and apply the rule")
    args = ap.parse_args()
    if args.assemble is not None:
        data = {"state": "2^3P", "rows": {}}
        for path in args.assemble:
            data["rows"].update(json.loads(pathlib.Path(path).read_text())["rows"])
        data["rows"] = dict(sorted(data["rows"].items(), key=lambda kv: int(kv[0])))
        h5 = {r["omega"]: float(r["values"]["Q27"]) for r in json.loads((HERE / "results_h5_23P.json").read_text())["runs"]}
        data["rule"] = apply_rule({int(k): v for k, v in data["rows"].items()}, h5)
        data["generated"] = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
        OUT_JSON.write_text(json.dumps(data, indent=1))
        print(json.dumps(data["rule"], indent=1))
        return
    out = pathlib.Path(args.out)
    data = json.loads(out.read_text()) if out.exists() else {"state": "2^3P", "rows": {}}
    for omega in args.omegas:
        st = load_cached_state(pathlib.Path(args.cache) / f"23P_{omega}.json")
        orders = (ORDERS["high"], ORDERS["low"]) if omega == max(OMEGAS) else (ORDERS["high"],)
        data["rows"][str(omega)] = compute_row(st, orders)
        out.write_text(json.dumps(data, indent=1))
        print(omega, data["rows"][str(omega)]["laplacian"], data["rows"][str(omega)]["seconds"], flush=True)


if __name__ == "__main__":
    main()
