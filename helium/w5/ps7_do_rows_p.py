#!/usr/bin/env python3
"""Task W5, run 72: rule PS7, the 3D^o (Q_B) spin row of PYP21 Table 3 for helium 2^3P on larger 3D^o bases
(plain sums, as rule PS1's; every number from it is an **estimate**).

    OMP_NUM_THREADS=1 python helium/w5/ps7_do_rows_p.py row --omega 10 --omega-d 12 --n 8   # one production row
    python helium/w5/ps7_do_rows_p.py value                                                # rule PS7, applied once

Why. After rules S11 to S17, S_spin(2^3P)'s u is, part by part (NOTES 75 and later): PT1's 3P^o (Q_B) row
1.29e-4; the 3F^o (Q_D) row 1.04e-4 (twice 5.2e-5); rule PS1's plain 3D^o (Q_B) row 9.8e-5; PS2's 3P^o (Q_D)
row 7.5e-5 (twice); the rest below 2e-5. Rules PT2 to PT7 tried to sharpen PT1's row on a larger state basis
and gave no value (their check D, NOTES 76 to 80). PS1's 3D^o row has not been touched since run 6. Its u is
4 |D10|, PS1's 1/Omega judgment on its last step D10 = V(10, 8, 8) - V(8, 6, 8) = -2.45e-5, a step in which the
state basis (Omega 8 -> 10) and the 3D^o basis (Omega_D 6 -> 8, N_d 252 -> 495) grew together. This rule
measures what the plain sum does on larger 3D^o bases at PS1's value state, as rules PS3 to PS6 did for the
3F^o row (whose steps then fell faster than PS2's three rows suggested): Omega_D = 9 to 12 (N_d = 660, 858,
1092, 1365), with a state step and a quadrature order step at Omega_D = 10.

What is computed. Exactly PS1's 3D^o row (ps_sources.source_vectors and unit_forms, restricted to the 3D^o
family, by the same code path: the quadrature ea_prime.log_rule, chunk 1500, the state of sp1_shr_p.solve_p,
the unit operators of family B (ps_sources.unit_tensors with sign2 = +1), the symmetric traceless part of F
(ps_sources.split), the projection ps_sources.project with the triplet sign on ps_sources.d_basis(Omega_D)
(odd_states kind 'n1' on the state's two exponent pairs, both orders), the exact matrices
singlet_odd.build_components_sigma(d_basis, -1), the same 512-bit solve (ps_sources.plain_form's arb
operations), the normalization T = G / (3 s_ref), PS1's noise size 1e-13 and PS1's noise seed for this family
(20261229 + 2 = 20261231, ps_sources._with_noise on the two unit vectors), and the row as its label states,
(2/(3 pi)) (1/2) [Q'_B x Q_B + Q_B x Q'_B] (ps_sources.rows_from_forms' formula). Only the 3D^o basis size
changes. The solve also returns the arb radius of each diagonal form, recorded here (PS1's code dropped it).
The 3P^o, 1P^o and 1D^o families are not computed.

RULE PS7 (written and pushed before any production row; PREREGISTRATION.md section 2; PS1's and PS3's form):
  - Production rows (Omega of the state, Omega_D, quadrature order), fixed now; nothing else counts:
        the 3D^o sequence at PS1's value state: (10, 8, 8), (10, 9, 8), (10, 10, 8), (10, 11, 8), (10, 12, 8);
        a state step:        (8, 10, 8)  against (10, 10, 8);
        a quadrature order:  (10, 10, 10) against (10, 10, 8).
    Each row once, one thread, with a host record and the process's peak memory.
  - Value: V(10, 12, 8).
  - u, added linearly:
      the basis term, the largest of: twice |D12| (D12 = V(10, 12, 8) - V(10, 11, 8)); 11 |D12|, the remaining
        tail of V = V_inf + c/Omega_D after Omega_D = 12 for steps of one (PS1's 1/Omega judgment, as PS3 used it);
        and the tail |c| 12^-p of the power law V = V_inf + c Omega_D^-p through Omega_D = 10, 11, 12, solved
        for p > 0 (PS1's power tail, on these three rows);
      the state term, 4 |V(10, 10, 8) - V(8, 10, 8)| (PS1's 1/Omega judgment for a step of two at Omega = 10);
      the order term, twice |V(10, 10, 10) - V(10, 10, 8)|;
      the noise term, |row from the perturbed source vectors - row| at the value row;
      half the |asymmetry| (Q'_B x Q_B against Q_B x Q'_B) at the value row (PS1's term).
  - Checks; if any fails, the rule gives no value:
    (1) |norm_ratio - 1| <= 1e-6 in every production row (the quadrature gives the state's norm);
    (2) Cauchy-Schwarz, (Q'_B x Q_B)^2 <= (Q_B x Q_B)(Q'_B x Q'_B), in every row (PS1's check 3);
    (3) Q_B x Q_B < 0 and Q'_B x Q'_B < 0 in every row (G is negative definite on 3D^o; PS1's check 4);
    (4) the noise term and the half asymmetry are each at most 1 % of |value| (PS1's check 5);
    (5) the code reproduces PS1: the row (10, 8, 8) equals the 3D^o row of PS1's committed row (10, 8, 8)
        (ps1_rows/ps1_O10_D8_n8.json) to 1e-10 relative, in its row and its noise row, with the same N, N_d,
        energy, order, chunk and noise size;
    (6) the arb radius of every diagonal form is at most 1e-20 of its value (512 bits suffice for these bases);
    (7) D11 = V(10, 11, 8) - V(10, 10, 8) and D12 have the same sign and |D12| < (ln(12/11)/ln(11/10)) |D11|
        = 0.9129 |D11| (so that a power law with p > 0 passes through the three rows; PS1's check 6 on these rows).
    A rule that gives no value is not changed afterwards.
  - As information (no part of the value or u): every step of the 3D^o sequence and their ratios, the local power
    exponents through each three consecutive rows, and the remaining tails of PS1's three rows.
  - Use: PS7 changes no total or table itself. If it gives a value, a later rule, pushed before its values, may
    put PS7's value and u in place of PS1's 3D^o (Q_B) row in the 2^3P assembly (S_spin), as rule S15 did with
    PS3's 3F^o row. PS1's other three rows stay as they are. If PS7 gives no value, PS1's row stays in use.
  - Forecast, written now and not part of the rule: every check passes; the 3D^o steps are all negative and fall
    (|D9| > |D10| > |D11| > |D12|); V(10, 12, 8) between -0.00108 and -0.00104; u between 2e-5 and 9e-5, so below
    PS1's 9.8e-5; the state term below 5e-6 and the order term below 1e-9; each row under 20 minutes on one
    thread and under 5 GB.

Not blind. Known when this rule was written: PS1's four rows, values and u (ps1_value_output.txt), among them the
3D^o rows -0.000964830, -0.001008678, -0.001033171 at (Omega, Omega_D) = (6, 4), (8, 6), (10, 8); that run 6
compared PS1's rows with the printed ones (all about twice the printed value, M3; compare_ps1's output not
opened in this run); the 3D^o basis sizes at Omega_D = 8 to 13 (495, 660, 858, 1092, 1365, 1680; counted in this
run, without any matrix, source vector or row); the timings of the 3F^o rows of PS3 to PS6. No 3D^o row beyond
Omega_D = 8, and no 3D^o row at the Omega = 10 state with any other Omega_D, had been formed before this rule
was pushed.
"""

import argparse
import json
import math
import pathlib
import resource
import sys
import time

import flint
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w5", "helium/w3", "helium/w2", "helium/wavefunctions", "helium/checks/h5"):
    sys.path.insert(0, str(ROOT / sub))
import ea_prime as ep  # noqa: E402
import el3_p_sym as eps  # noqa: E402
import ps3_fo_rows_p as ps3  # noqa: E402  (power_tail, host_record: unchanged)
import ps_sources as ps  # noqa: E402
import quadrature as qd  # noqa: E402
import singlet_odd  # noqa: E402
import sp1_shr_p as sp1  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402

TWO_PI2 = 2 * math.pi**2
FAMILY = "B"                          # Q_B, 3D^o: sign2 = +1, triplet exchange sign -1 (ps_sources.FAMILY_SIGN)
ROW_F = 2 / 3                         # ps_sources.ROW_FAMILY's prefactor of the 3D^o (Q_B) row
D_SEQUENCE = [(10, 8, 8), (10, 9, 8), (10, 10, 8), (10, 11, 8), (10, 12, 8)]
STATE_STEP = ((8, 10, 8), (10, 10, 8))
ORDER_STEP = ((10, 10, 8), (10, 10, 10))
PRODUCTION = D_SEQUENCE + [(8, 10, 8), (10, 10, 10)]
VALUE_ROW = (10, 12, 8)
REPRO_ROW = (10, 8, 8)
CHUNK = 1500
PREC = 512
NOISE_EPS = 1e-13
NOISE_SEED = 20261231                 # PS1's seed for 3D^o: ps_sources.unit_forms, 20261229 + 2 + 0
P_LIMIT = math.log(12 / 11) / math.log(11 / 10)
REPRO_TOL = 1e-10
RADIUS_TOL = 1e-20
SMALL = 0.01
ROWS_DIR = HERE / "ps7_rows"
PS1_ROW_FILE = HERE / "ps1_rows" / "ps1_O10_D8_n8.json"
VALUE_FILE = HERE / "ps7_value.json"
OUTPUT_FILE = HERE / "ps7_value_output.txt"
PS1_DO = {"rows": ((6, 4, -0.000964830), (8, 6, -0.001008678), (10, 8, -0.001033171)), "value": -0.001033171,
          "u": 9.80e-5, "note": "ps1_value_output.txt, for reference only"}


def row_file(key, directory=ROWS_DIR):
    return pathlib.Path(directory) / f"ps7_O{key[0]}_D{key[1]}_n{key[2]}.json"


def do_source_vectors(st, dbasis, n=8, chunk=CHUNK):
    """PS1's 3D^o source vectors of family B's two unit operators (sums over the nine components / 2 pi^2), the
    quadrature norm and the trace's and F's largest sizes, by ps_sources.source_vectors' code restricted to 3D^o."""
    ev = Evaluator2(st.float_coefficients())
    r1, r2, r, w, *_ = ep.log_rule(n)
    sign2, sigma = ps.FAMILY_SIGN[FAMILY]
    vec = {u: np.zeros(len(dbasis)) for u in ps.UNITS}
    sums = {"norm": 0.0, "trace_max": 0.0, "F_max": 0.0, "points": int(r1.size)}
    prims = [f for _, f in dbasis]
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a = r1[sl], r2[sl], r[sl]
        ww = w[sl] / TWO_PI2
        psi, grad, _ = cartesian_derivatives(ev, "P", a1, a2, a)
        x1, x2, xr = qd.frame(a1, a2, a)
        sums["norm"] += float(np.einsum("n,nm,nm->", ww, psi, psi))
        dphi, dphit = eps.primitives_at(prims, a1, a2, a)
        F = ps.unit_tensors(grad, x1, x2, xr, a1, a2, a, sign2)
        for u in ps.UNITS:
            tr, _, Sv = ps.split(F[u])
            sums["trace_max"] = max(sums["trace_max"], float(np.max(np.abs(tr))))
            sums["F_max"] = max(sums["F_max"], float(np.max(np.abs(F[u]))))
            vec[u] += ps.project(dbasis, x1, x2, dphi, dphit, Sv, ww, sigma)
    return vec, sums


def do_forms(vec, Sd, Hd, energy, s_ref, prec=PREC, noise_eps=NOISE_EPS, seed=NOISE_SEED):
    """T(c, d) and T_noise(c, d) of the 3D^o family (ps_sources.unit_forms' 3D^o block) and the diagonal forms'
    arb radii relative to their values (ps3.plain_form_rad: ps_sources.plain_form's arb operations)."""
    cols = ps._with_noise([vec[u] for u in ps.UNITS], noise_eps, seed)
    G, rads = ps3.plain_form_rad(Sd, Hd, energy, cols, prec=prec)
    scale = 1.0 / (3 * s_ref)
    T = [[scale * G[i][j] for j in range(2)] for i in range(2)]
    Tn = [[scale * G[2 + i][2 + j] for j in range(2)] for i in range(2)]
    return T, Tn, rads


def do_row_from_forms(T, Tn):
    """The 3D^o (Q_B) row and its diagonal forms by ps_sources.rows_from_forms' formula."""
    q = ps.operator_coefficients()

    def form(M, left, right):
        return sum(q[left][c] * q[right][d] * M[c][d] for c in range(2) for d in range(2))

    qp, qq = f"Q'_{FAMILY}", f"Q_{FAMILY}"
    return {"row": ROW_F / math.pi * 0.5 * (form(T, qp, qq) + form(T, qq, qp)),
            "row_noise": ROW_F / math.pi * 0.5 * (form(Tn, qp, qq) + form(Tn, qq, qp)),
            "asymmetry": ROW_F / math.pi * (form(T, qp, qq) - form(T, qq, qp)),
            "QQ": form(T, qq, qq), "QpQp": form(T, qp, qp), "QpQ": form(T, qp, qq)}


def do_row(omega, omega_d, n=8, chunk=CHUNK, prec=PREC, noise_eps=NOISE_EPS, seed=NOISE_SEED, log=print):
    """One row: the 2^3P state at omega, 3D^o at omega_d, quadrature order n (PS1's 3D^o code path)."""
    t0 = time.time()
    st, _, _ = sp1.solve_p(omega, prec=prec)
    t_state = time.time()
    dbasis = ps.d_basis(omega_d)
    vec, sums = do_source_vectors(st, dbasis, n=n, chunk=chunk)
    t_q = time.time()
    s_ref = float(st.s.mid())
    Sd, Td, Vd, Wd = singlet_odd.build_components_sigma(dbasis, ps.FAMILY_SIGN[FAMILY][1])
    t_m = time.time()
    T, Tn, rads = do_forms(vec, Sd, Td - 2 * Vd + Wd, st.energy, s_ref, prec=prec, noise_eps=noise_eps, seed=seed)
    r = do_row_from_forms(T, Tn)
    out = {"state": "2^3P", "omega": omega, "N": len(st.basis), "omega_d": omega_d, "N_d": len(dbasis),
           "E": st.energy.str(22, radius=False), "quadrature_n": n, "points": sums["points"], "chunk": chunk,
           "rule": "log", "prec": prec, "noise_eps": noise_eps, "noise_seed": seed,
           "norm_ratio": sums["norm"] / (3 * s_ref), "trace_max": sums["trace_max"], "F_max": sums["F_max"],
           "T": T, "T_noise": Tn, "radius_rel": rads, **r,
           "seconds_state": round(t_state - t0), "seconds_quadrature": round(t_q - t_state),
           "seconds_matrices": round(t_m - t_q), "seconds_solve": round(time.time() - t_m),
           "seconds": round(time.time() - t0)}
    log(f"  3D^o row of Q_B, 2^3P Omega {omega} (N {out['N']}), 3D^o Omega {omega_d} (N {out['N_d']}), order {n}: "
        f"{out['row']:.12f}; norm {out['norm_ratio'] - 1:.1e}, radius {max(rads):.1e} ({out['seconds']} s)")
    return out


def run_row(omega, omega_d, n, directory=ROWS_DIR, log=print):
    key = (omega, omega_d, n)
    if key not in PRODUCTION:
        raise SystemExit(f"{key} is not a production row of rule PS7")
    f = row_file(key, directory)
    if f.exists():
        raise SystemExit(f"{f} exists: rule PS7's rows are never rerun")
    f.parent.mkdir(parents=True, exist_ok=True)
    host = ps3.host_record()
    data = do_row(omega, omega_d, n=n, log=log)
    data["rule"] = "PS7"
    data["host"] = host
    data["peak_rss_kB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    f.write_text(json.dumps(data, indent=1) + "\n")
    return f


def load_rows(directory=ROWS_DIR):
    rows = {}
    for key in PRODUCTION:
        f = row_file(key, directory)
        if not f.exists():
            raise SystemExit(f"missing production row {f.name}: rule PS7 gives no value")
        d = json.loads(f.read_text())
        if ((d["omega"], d["omega_d"], d["quadrature_n"]) != key or d["chunk"] != CHUNK or d["noise_eps"] != NOISE_EPS
                or d["noise_seed"] != NOISE_SEED or d["prec"] != PREC or d.get("rule") != "PS7"):
            raise SystemExit(f"{f.name} is not the production row {key} of rule PS7")
        rows[key] = d
    return rows


def apply_rule(rows, ps1_row):
    """Rule PS7 on its seven rows and PS1's committed row (10, 8, 8). Returns (result, lines)."""
    checks, lines = {}, []
    lines.append("W5 run 72: rule PS7, the 3D^o (Q_B) spin row of PYP21 Table 3 for 2^3P on larger 3D^o bases "
                 "(plain sums; estimates)")
    lines.append("rows (alpha^7 m, as the label states, (2/(3 pi)) T_3Do; it enters E_SE^sec once):")
    for key in PRODUCTION:
        r = rows[key]
        lines.append(f"  Omega {key[0]} (N {r['N']}), Omega_D {key[1]} (N_d {r['N_d']}), order {key[2]}: "
                     f"{r['row']:.12f}  (noise row {r['row_noise']:.12f}; norm {r['norm_ratio'] - 1:+.1e}, "
                     f"radius {max(r['radius_rel']):.1e}; {r['seconds']} s, "
                     f"peak {r.get('peak_rss_kB', 0) / 1e6:.2f} GB)")
    checks["1_quadrature_norm"] = all(abs(rows[k]["norm_ratio"] - 1) <= 1e-6 for k in PRODUCTION)
    checks["2_cauchy_schwarz"] = all(rows[k]["QpQ"] ** 2 <= rows[k]["QQ"] * rows[k]["QpQp"] for k in PRODUCTION)
    checks["3_negative_diagonals"] = all(rows[k]["QQ"] < 0 and rows[k]["QpQp"] < 0 for k in PRODUCTION)
    v = {k: rows[k]["row"] for k in PRODUCTION}
    value = v[VALUE_ROW]
    noise = abs(rows[VALUE_ROW]["row_noise"] - value)
    half_asym = 0.5 * abs(rows[VALUE_ROW]["asymmetry"])
    checks["4_noise_and_asymmetry_small"] = noise <= SMALL * abs(value) and half_asym <= SMALL * abs(value)
    p1 = ps1_row["rows"]["3Do"]
    rr = rows[REPRO_ROW]
    rep_row = abs(rr["row"] - p1["row"]) / abs(p1["row"])
    rep_noise = abs(rr["row_noise"] - p1["row_noise"]) / abs(p1["row_noise"])
    same = (rr["N"] == ps1_row["N"] and rr["N_d"] == ps1_row["N_d"] and rr["E"] == ps1_row["E"]
            and ps1_row["omega"] == REPRO_ROW[0] and ps1_row["omega_d"] == REPRO_ROW[1]
            and ps1_row["quadrature_n"] == REPRO_ROW[2] and ps1_row["chunk"] == CHUNK
            and ps1_row["noise_eps"] == NOISE_EPS and ps1_row.get("rule") == "PS1")
    checks["5_reproduces_ps1"] = bool(same and rep_row <= REPRO_TOL and rep_noise <= REPRO_TOL)
    radius = max(max(rows[k]["radius_rel"]) for k in PRODUCTION)
    checks["6_radius"] = radius <= RADIUS_TOL
    seq = [v[k] for k in D_SEQUENCE]
    steps = {f"D{D_SEQUENCE[i][1]}": seq[i] - seq[i - 1] for i in range(1, len(seq))}
    d11, d12 = steps["D11"], steps["D12"]
    checks["7_power_law"] = bool(d11 != 0 and d12 / d11 > 0 and abs(d12) < P_LIMIT * abs(d11))
    tail, p = ps3.power_tail((10, 11, 12), (v[(10, 10, 8)], v[(10, 11, 8)], v[(10, 12, 8)]))
    basis = max(2 * abs(d12), 11 * abs(d12), tail if tail is not None else 0.0)
    state = 4 * abs(v[STATE_STEP[1]] - v[STATE_STEP[0]])
    order = 2 * abs(v[ORDER_STEP[1]] - v[ORDER_STEP[0]])
    overall = all(checks.values())
    u = basis + state + order + noise + half_asym
    ratios = {f"D{D_SEQUENCE[i][1]}/D{D_SEQUENCE[i - 1][1]}": steps[f"D{D_SEQUENCE[i][1]}"]
              / steps[f"D{D_SEQUENCE[i - 1][1]}"] for i in range(2, len(seq))}
    local_p = {}
    for i in range(2, len(seq)):
        xs = tuple(D_SEQUENCE[j][1] for j in (i - 2, i - 1, i))
        t, pp = ps3.power_tail(xs, (seq[i - 2], seq[i - 1], seq[i]))
        local_p[f"{xs[0]}-{xs[1]}-{xs[2]}"] = {"tail": t, "p": pp}
    result = {"rule": "PS7", "checks": checks, "has_value": overall,
              "value": value if overall else None, "u": u if overall else None,
              "row_at_value_row": value,
              "parts": {"basis": basis, "twice_step": 2 * abs(d12), "one_over_omega_tail": 11 * abs(d12),
                        "power_tail": tail, "power_p": p, "state": state, "order": order, "noise": noise,
                        "half_asymmetry": half_asym},
              "steps": steps, "step_ratios": ratios, "local_power": local_p,
              "reproduction": {"row_rel": rep_row, "noise_rel": rep_noise, "same_basis_and_state": same,
                               "ps1_row": p1["row"], "ps7_row": rr["row"]},
              "max_radius_rel": radius, "sequence": seq, "ps1_value": PS1_DO}
    lines.append("checks: " + ", ".join(f"{k} {'pass' if ok else 'FAIL'}" for k, ok in checks.items()))
    lines.append(f"  check 5: |PS7 - PS1| / |PS1| = {rep_row:.1e} (row), {rep_noise:.1e} (noise row); "
                 f"same N, N_d, E: {same}")
    lines.append(f"  check 6: largest arb radius / |form| = {radius:.1e}")
    lines.append("3D^o sequence at Omega = 10, order 8 (Omega_D 8 to 12): " + ", ".join(f"{x:.12f}" for x in seq))
    lines.append("  steps: " + ", ".join(f"{k} {x:+.4e}" for k, x in steps.items()))
    lines.append("  step ratios: " + ", ".join(f"{k} {x:.4f}" for k, x in ratios.items()))
    lines.append("  local power laws: " + ", ".join(
        f"{k}: " + ("none" if d["p"] is None else f"p {d['p']:.3f}, tail {d['tail']:.3e}") for k, d in local_p.items()))
    tail_text = "none" if tail is None else f"{tail:.3e} at p = {p:.3f}"
    lines.append(f"  basis term {basis:.3e} (2|D12| {2 * abs(d12):.3e}, 11|D12| {11 * abs(d12):.3e}, power tail "
                 f"{tail_text}); state term {state:.3e}; order term {order:.3e}; noise {noise:.1e}; "
                 f"half asymmetry {half_asym:.1e}")
    if overall:
        lines.append(f"=> 3D^o (Q_B): value {value:.12f}, u {u:.3e} (rule PS7)")
    else:
        lines.append(f"=> no value: a check fails (row at {VALUE_ROW}: {value:.12f}); PS1's row stays in use")
    lines.append(f"For reference: PS1's 3D^o value {PS1_DO['value']}, u {PS1_DO['u']:.2e} (ps1_value_output.txt). "
                 "Every number here is an estimate; no printed value is used or compared here.")
    return result, lines


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("row")
    r.add_argument("--omega", type=int, required=True)
    r.add_argument("--omega-d", type=int, required=True)
    r.add_argument("--n", type=int, default=8)
    sub.add_parser("value")
    args = ap.parse_args(argv)
    if args.cmd == "row":
        print(run_row(args.omega, args.omega_d, args.n))
        return
    if VALUE_FILE.exists():
        raise SystemExit(f"{VALUE_FILE} exists: rule PS7 is applied once")
    rows = load_rows()
    result, lines = apply_rule(rows, json.loads(PS1_ROW_FILE.read_text()))
    VALUE_FILE.write_text(json.dumps(result, indent=1) + "\n")
    OUTPUT_FILE.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
