#!/usr/bin/env python3
"""Task W5, run 64: rule PS3, the 3F^o Q_D spin row of PYP21 Table 3 for helium 2^3P on larger 3F^o bases
(plain sums, as rule PS2's; every number from it is an **estimate**).

    OMP_NUM_THREADS=1 python helium/w5/ps3_fo_rows_p.py row --omega 10 --omega-f 8 --n 8   # one production row
    python helium/w5/ps3_fo_rows_p.py value                                               # rule PS3, applied once

Why. The u of the preregistered 2^3P total (1.35e-3 alpha^7 m; NOTES 69e) has S_spin as its largest part
(6.7e-4), and the largest single piece of that is rule PS2's 3F^o row of Q_D x Q_D (ps2_qd_rows_p.py, run 6):
value -0.000411191, u 1.75e-4, counted twice (Q'_D = 2 Q_D), so 3.5e-4 of the total's u. That u is PS2's
power-law tail with p = 0.39, fitted through three rows whose 3F^o bases are tiny: Omega_F = 2, 3, 4 (N_f = 60,
120, 210), each paired with a different state and 3D^o basis. NOTES 53g and later sections list a transformed
sum for this row (it needs the F basis's Laplacians, new code over several runs). Before that method work, this
rule measures what the plain sum does on larger 3F^o bases, which costs only rows: Omega_F = 5 to 8 (N_f = 336,
504, 720, 990), with the state held at PS2's value row (Omega = 10). If the steps fall faster than PS2's three
rows suggest, the row's u falls by the same convention; if not, that is measured too.

What is computed. Exactly PS2's 3F^o row (ps_sources.qd_source_vectors and qd_forms, restricted to 3F^o, by
the same code path: the same quadrature ea_prime.log_rule, chunk 1500, the same state, the same split of
X = Q_D Psi by W3's identity `30`, the same projection ps_sources.project with the triplet sign, the same exact
matrices singlet_odd.build_components_sigma(f_basis, -1), the same 512-bit solve, PS2's noise size 1e-13 and
PS2's noise seed for this family, 20261232). Only the 3F^o basis size changes (ps_sources.f_basis: odd_states
kinds '111' and '112' on the state's two exponent pairs, both orders). The row as its label states is
(1/(3 pi)) T_3Fo with T_3Fo = s^T (E S - H)^-1 s / (3 s_ref) (QD_FACTOR 1), and it enters E_SE^sec twice.
The solve also returns the arb radius of each form, recorded here (PS2's code dropped it).

RULE PS3 (written and pushed before any production row; PREREGISTRATION.md section 2; PS2's form):
  - Production rows (Omega of the state, Omega_F, quadrature order), fixed now; nothing else counts:
        the 3F^o sequence at the value row's state: (10, 4, 8), (10, 5, 8), (10, 6, 8), (10, 7, 8), (10, 8, 8);
        a state step:        (8, 6, 8)   against (10, 6, 8);
        a quadrature order:  (10, 6, 10) against (10, 6, 8).
    Each row once, one thread, with a host record and the process's peak memory.
  - Value: V(10, 8, 8).
  - u, added linearly:
      the basis term, the largest of: twice |D8| (D8 = V(10, 8, 8) - V(10, 7, 8)); 7 |D8|, the remaining tail
        of V = V_inf + c/Omega_F after Omega_F = 8 (PS1's 1/Omega judgment, for steps of one); and the tail
        |c| 8^-p of the power law V = V_inf + c Omega_F^-p through Omega_F = 6, 7, 8 (PS1's power tail, on
        these three rows), solved for p > 0;
      the state term, 4 |V(10, 6, 8) - V(8, 6, 8)| (PS1's 1/Omega judgment for a step of two at Omega = 10);
      the order term, twice |V(10, 6, 10) - V(10, 6, 8)|;
      the noise term, |row from the perturbed source vector - row| at the value row.
  - Checks; if any fails, the rule gives no value:
    (1) |norm_ratio - 1| <= 1e-6 in every production row (the quadrature gives the state's norm);
    (2) the split X = rebuild(T1, T2, T3) holds to 1e-12 (relative) at every point of every row;
    (3) T_3Fo < 0 in every row (G is negative definite on 3F^o);
    (4) the noise term is at most 1 % of |value|;
    (5) the code reproduces PS2: the row (10, 4, 8) equals the 3F^o row of PS2's committed row (10, 8, 4, 8)
        (ps2_rows/ps2_O10_D8_F4_n8.json) to 1e-10 relative, in its row and its noise row, with the same N, N_f
        and energy;
    (6) the arb radius of every form is at most 1e-20 of its value (512 bits suffice for these bases);
    (7) D7 = V(10, 7, 8) - V(10, 6, 8) and D8 have the same sign and |D8| < (ln(8/7)/ln(7/6)) |D7| = 0.8662 |D7|
        (so that a power law with p > 0 passes through the three rows; PS2's check 5 on these rows).
    A rule that gives no value is not changed afterwards.
  - As information (no part of the value or u): every step of the 3F^o sequence and their ratios, and the
    local power exponents through each three consecutive rows.
  - Use: PS3 changes no total or table itself. If it gives a value, a later rule, pushed before its values, may
    put PS3's value and u in place of PS2's 3F^o row in the 2^3P assembly (S_spin, the Q_D rows counted twice),
    as rule S11 did with PT1's rows. PS2's 3P^o and 3D^o rows of Q_D stay as they are. If PS3 gives no value,
    PS2's row stays in use.
  - Forecast, written now and not part of the rule: the 3F^o steps fall (|D5| > |D6| > |D7| > |D8|), all
    negative; V(10, 8, 8) between -4.7e-4 and -4.2e-4; u between 2e-5 and 1.5e-4, so below PS2's 1.75e-4 but not
    by more than about a factor 8; the state term below 1e-6 and the order term below 1e-9; each row under 20
    minutes on one thread.

Not blind. Known when this rule was written: PS2's rows, value and u (ps2_value_output.txt); PT1's transformed
3P^o and 1P^o rows; that run 6 compared PS2's three rows with the printed Q_D rows (compare_ps2.py; I have not
opened its output in this run); the F basis sizes at Omega_F = 2 to 9 and the time of the exact matrix build at
Omega_F = 4 and 5 (14.5 s and 19.9 s; timed in this run, without any source vector or row). One test of this
code before the push, not a production row: at Omega = 3, Omega_F = 1, quadrature order 4, fo_row equals
ps_sources.qd_row's 3F^o row bit for bit, in its row and its noise row (-0.000326953099328). No 3F^o row beyond
Omega_F = 4 had been formed before this rule was pushed.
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
import ps_sources as ps  # noqa: E402
import quadrature as qd  # noqa: E402
import singlet_odd  # noqa: E402
import sp1_shr_p as sp1  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402

TWO_PI2 = 2 * math.pi**2
F_SEQUENCE = [(10, 4, 8), (10, 5, 8), (10, 6, 8), (10, 7, 8), (10, 8, 8)]
STATE_STEP = ((8, 6, 8), (10, 6, 8))
ORDER_STEP = ((10, 6, 8), (10, 6, 10))
PRODUCTION = F_SEQUENCE + [(8, 6, 8), (10, 6, 10)]
VALUE_ROW = (10, 8, 8)
REPRO_ROW = (10, 4, 8)
CHUNK = 1500
PREC = 512
NOISE_EPS = 1e-13
NOISE_SEED = 20261232                 # PS2's seed for 3F^o: ps_sources.qd_forms, 20261230 + 1 + 1
P_LIMIT = math.log(8 / 7) / math.log(7 / 6)
REPRO_TOL = 1e-10
RADIUS_TOL = 1e-20
ROWS_DIR = HERE / "ps3_rows"
PS2_ROW_FILE = HERE / "ps2_rows" / "ps2_O10_D8_F4_n8.json"
VALUE_FILE = HERE / "ps3_value.json"
OUTPUT_FILE = HERE / "ps3_value_output.txt"


def row_file(key, directory=ROWS_DIR):
    return pathlib.Path(directory) / f"ps3_O{key[0]}_F{key[1]}_n{key[2]}.json"


def fo_source_vector(st, fbasis, n=8, chunk=CHUNK):
    """PS2's 3F^o source vector (sum over the 27 components / 2 pi^2), the quadrature norm and the largest split
    error, by ps_sources.qd_source_vectors' code restricted to 3F^o."""
    ev = Evaluator2(st.float_coefficients())
    r1, r2, r, w, *_ = ep.log_rule(n)
    vec = np.zeros(len(fbasis))
    sums = {"norm": 0.0, "split_error": 0.0, "points": int(r1.size)}
    prims = [f for _, f in fbasis]
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a = r1[sl], r2[sl], r[sl]
        ww = w[sl] / TWO_PI2
        psi, _, _ = cartesian_derivatives(ev, "P", a1, a2, a)
        x1, x2, xr = qd.frame(a1, a2, a)
        sums["norm"] += float(np.einsum("n,nm,nm->", ww, psi, psi))
        X = np.einsum("nij,nk->nijk", ps.qd_tensor(xr, a), psi)
        T1, T2, T3 = eps.parts(X)
        err = np.max(np.abs(eps.rebuild(T1, T2, T3) - X)) / (1 + np.max(np.abs(X)))
        sums["split_error"] = max(sums["split_error"], float(err))
        phi, phit = eps.primitives_at(prims, a1, a2, a)
        vec += ps.project(fbasis, x1, x2, phi, phit, T3.reshape(a1.size, 27), ww, -1)
    return vec, sums


def plain_form_rad(S, H, energy, cols, prec=PREC):
    """ps_sources.plain_form (the same arb operations), also returning each diagonal form's radius / |mid|."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        n, k = S.nrows(), len(cols)
        A = flint.arb_mat(S) * energy - flint.arb_mat(H)
        B = flint.arb_mat([[ps._arb(cols[j][i]) for j in range(k)] for i in range(n)])
        C = A.solve(B)
        G = B.transpose() * C
        mids = [[float(G[i, j].mid()) for j in range(k)] for i in range(k)]
        rads = [float(G[i, i].rad()) / abs(mids[i][i]) if mids[i][i] != 0 else math.inf for i in range(k)]
        return mids, rads
    finally:
        flint.ctx.prec = old


def fo_row(omega, omega_f, n=8, chunk=CHUNK, prec=PREC, noise_eps=NOISE_EPS, seed=NOISE_SEED, log=print):
    """One row: the 2^3P state at omega, 3F^o at omega_f, quadrature order n (PS2's 3F^o code path)."""
    t0 = time.time()
    st, _, _ = sp1.solve_p(omega, prec=prec)
    t_state = time.time()
    fbasis = ps.f_basis(omega_f)
    vec, sums = fo_source_vector(st, fbasis, n=n, chunk=chunk)
    t_q = time.time()
    s_ref = float(st.s.mid())
    Sx, Tx, Vx, Wx = singlet_odd.build_components_sigma(fbasis, -1)
    t_m = time.time()
    cols = ps._with_noise([vec], noise_eps, seed)
    G, rads = plain_form_rad(Sx, Tx - 2 * Vx + Wx, st.energy, cols, prec=prec)
    T = ps.QD_FACTOR["3Fo"] * G[0][0] / (3 * s_ref)
    T_noise = ps.QD_FACTOR["3Fo"] * G[1][1] / (3 * s_ref)
    out = {"state": "2^3P", "omega": omega, "N": len(st.basis), "omega_f": omega_f, "N_f": len(fbasis),
           "E": st.energy.str(22, radius=False), "quadrature_n": n, "points": sums["points"], "chunk": chunk,
           "rule": "log", "prec": prec, "noise_eps": noise_eps, "noise_seed": seed,
           "norm_ratio": sums["norm"] / (3 * s_ref), "split_error": sums["split_error"],
           "T": T, "T_noise": T_noise, "row": T / (3 * math.pi), "row_noise": T_noise / (3 * math.pi),
           "radius_rel": rads, "seconds_state": round(t_state - t0), "seconds_quadrature": round(t_q - t_state),
           "seconds_matrices": round(t_m - t_q), "seconds_solve": round(time.time() - t_m),
           "seconds": round(time.time() - t0)}
    log(f"  3F^o row of Q_D, 2^3P Omega {omega} (N {out['N']}), 3F^o Omega {omega_f} (N {out['N_f']}), order {n}: "
        f"{out['row']:.12f}; norm {out['norm_ratio'] - 1:.1e}, split {out['split_error']:.1e}, "
        f"radius {max(rads):.1e} ({out['seconds']} s)")
    return out


def host_record():
    import sh3_shr_double12 as sh3            # the host record of rules SH3 to SH7
    return sh3.host_record()


def run_row(omega, omega_f, n, directory=ROWS_DIR, log=print):
    key = (omega, omega_f, n)
    if key not in PRODUCTION:
        raise SystemExit(f"{key} is not a production row of rule PS3")
    f = row_file(key, directory)
    if f.exists():
        raise SystemExit(f"{f} exists: rule PS3's rows are never rerun")
    f.parent.mkdir(parents=True, exist_ok=True)
    host = host_record()
    data = fo_row(omega, omega_f, n=n, log=log)
    data["rule"] = "PS3"
    data["host"] = host
    data["peak_rss_kB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    f.write_text(json.dumps(data, indent=1) + "\n")
    return f


def load_rows(directory=ROWS_DIR):
    rows = {}
    for key in PRODUCTION:
        f = row_file(key, directory)
        if not f.exists():
            raise SystemExit(f"missing production row {f.name}: rule PS3 gives no value")
        d = json.loads(f.read_text())
        if (d["omega"], d["omega_f"], d["quadrature_n"]) != key or d["chunk"] != CHUNK or d["noise_eps"] != NOISE_EPS \
                or d["noise_seed"] != NOISE_SEED or d["prec"] != PREC or d.get("rule") != "PS3":
            raise SystemExit(f"{f.name} is not the production row {key} of rule PS3")
        rows[key] = d
    return rows


def power_tail(xs, vs):
    """|c| x3^-p for V = V_inf + c x^-p through three points (x1 < x2 < x3); (None, None) if no p > 0 fits."""
    (x1, x2, x3), (v1, v2, v3) = xs, vs
    d2, d3 = v2 - v1, v3 - v2
    limit = math.log(x3 / x2) / math.log(x2 / x1)
    if d2 == 0 or d3 / d2 <= 0 or d3 / d2 >= limit:
        return None, None
    rho = d3 / d2

    def ratio(p):
        return (x3**-p - x2**-p) / (x2**-p - x1**-p)

    lo, hi = 1e-9, 60.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if ratio(mid) > rho:
            lo = mid
        else:
            hi = mid
    p = 0.5 * (lo + hi)
    c = d3 / (x3**-p - x2**-p)
    return abs(c) * x3**-p, p


def apply_rule(rows, ps2_row):
    """Rule PS3 on its seven rows and PS2's committed row (10, 8, 4, 8). Returns (result, lines)."""
    checks, lines = {}, []
    lines.append("W5 run 64: rule PS3, the 3F^o Q_D spin row of PYP21 Table 3 for 2^3P on larger 3F^o bases "
                 "(plain sums; estimates)")
    lines.append("rows (alpha^7 m, as the label states, (1/(3 pi)) T_3Fo; it enters E_SE^sec twice):")
    for key in PRODUCTION:
        r = rows[key]
        lines.append(f"  Omega {key[0]} (N {r['N']}), Omega_F {key[1]} (N_f {r['N_f']}), order {key[2]}: "
                     f"{r['row']:.12f}  (noise row {r['row_noise']:.12f}; norm {r['norm_ratio'] - 1:+.1e}, "
                     f"split {r['split_error']:.1e}, radius {max(r['radius_rel']):.1e}; {r['seconds']} s, "
                     f"peak {r.get('peak_rss_kB', 0) / 1e6:.2f} GB)")
    checks["1_quadrature_norm"] = all(abs(rows[k]["norm_ratio"] - 1) <= 1e-6 for k in PRODUCTION)
    checks["2_split"] = all(rows[k]["split_error"] <= 1e-12 for k in PRODUCTION)
    checks["3_negative"] = all(rows[k]["T"] < 0 for k in PRODUCTION)
    v = {k: rows[k]["row"] for k in PRODUCTION}
    value = v[VALUE_ROW]
    noise = abs(rows[VALUE_ROW]["row_noise"] - value)
    checks["4_noise_small"] = noise <= 0.01 * abs(value)
    p2 = ps2_row["rows"]["3Fo"]
    rr = rows[REPRO_ROW]
    rep_row = abs(rr["row"] - p2["row"]) / abs(p2["row"])
    rep_noise = abs(rr["row_noise"] - p2["row_noise"]) / abs(p2["row_noise"])
    same = (rr["N"] == ps2_row["N"] and rr["N_f"] == ps2_row["N_f"] and rr["E"] == ps2_row["E"]
            and ps2_row["omega"] == REPRO_ROW[0] and ps2_row["omega_f"] == REPRO_ROW[1]
            and ps2_row["quadrature_n"] == REPRO_ROW[2] and ps2_row["chunk"] == CHUNK
            and ps2_row["noise_eps"] == NOISE_EPS)
    checks["5_reproduces_ps2"] = bool(same and rep_row <= REPRO_TOL and rep_noise <= REPRO_TOL)
    radius = max(max(rows[k]["radius_rel"]) for k in PRODUCTION)
    checks["6_radius"] = radius <= RADIUS_TOL
    seq = [v[k] for k in F_SEQUENCE]
    steps = {f"D{F_SEQUENCE[i][1]}": seq[i] - seq[i - 1] for i in range(1, len(seq))}
    d7, d8 = steps["D7"], steps["D8"]
    checks["7_power_law"] = bool(d7 != 0 and d8 / d7 > 0 and abs(d8) < P_LIMIT * abs(d7))
    tail, p = power_tail((6, 7, 8), (v[(10, 6, 8)], v[(10, 7, 8)], v[(10, 8, 8)]))
    basis = max(2 * abs(d8), 7 * abs(d8), tail if tail is not None else 0.0)
    state = 4 * abs(v[STATE_STEP[1]] - v[STATE_STEP[0]])
    order = 2 * abs(v[ORDER_STEP[1]] - v[ORDER_STEP[0]])
    overall = all(checks.values())
    u = basis + state + order + noise
    ratios = {f"D{F_SEQUENCE[i][1]}/D{F_SEQUENCE[i - 1][1]}": steps[f"D{F_SEQUENCE[i][1]}"] / steps[f"D{F_SEQUENCE[i - 1][1]}"]
              for i in range(2, len(seq))}
    local_p = {}
    for i in range(2, len(seq)):
        xs = tuple(F_SEQUENCE[j][1] for j in (i - 2, i - 1, i))
        t, pp = power_tail(xs, (seq[i - 2], seq[i - 1], seq[i]))
        local_p[f"{xs[0]}-{xs[1]}-{xs[2]}"] = {"tail": t, "p": pp}
    result = {"rule": "PS3", "checks": checks, "has_value": overall,
              "value": value if overall else None, "u": u if overall else None,
              "row_at_value_row": value,
              "parts": {"basis": basis, "twice_step": 2 * abs(d8), "one_over_omega_tail": 7 * abs(d8),
                        "power_tail": tail, "power_p": p, "state": state, "order": order, "noise": noise},
              "steps": steps, "step_ratios": ratios, "local_power": local_p,
              "reproduction": {"row_rel": rep_row, "noise_rel": rep_noise, "same_basis_and_state": same,
                               "ps2_row": p2["row"], "ps3_row": rr["row"]},
              "max_radius_rel": radius, "sequence": seq,
              "ps2_value": {"value": -0.000411191, "u": 1.75e-4, "note": "ps2_value_output.txt, for reference only"}}
    lines.append("checks: " + ", ".join(f"{k} {'pass' if ok else 'FAIL'}" for k, ok in checks.items()))
    lines.append(f"  check 5: |PS3 - PS2| / |PS2| = {rep_row:.1e} (row), {rep_noise:.1e} (noise row); same N, N_f, E: {same}")
    lines.append(f"  check 6: largest arb radius / |form| = {radius:.1e}")
    lines.append("3F^o sequence at Omega = 10, order 8 (Omega_F 4 to 8): " + ", ".join(f"{x:.12f}" for x in seq))
    lines.append("  steps: " + ", ".join(f"{k} {x:+.4e}" for k, x in steps.items()))
    lines.append("  step ratios: " + ", ".join(f"{k} {x:.4f}" for k, x in ratios.items()))
    lines.append("  local power laws: " + ", ".join(
        f"{k}: " + ("none" if d["p"] is None else f"p {d['p']:.3f}, tail {d['tail']:.3e}") for k, d in local_p.items()))
    tail_text = "none" if tail is None else f"{tail:.3e} at p = {p:.3f}"
    lines.append(f"  basis term {basis:.3e} (2|D8| {2 * abs(d8):.3e}, 7|D8| {7 * abs(d8):.3e}, power tail {tail_text}); "
                 f"state term {state:.3e}; order term {order:.3e}; noise {noise:.1e}")
    if overall:
        lines.append(f"=> 3F^o (Q_D): value {value:.12f}, u {u:.3e} (rule PS3)")
    else:
        lines.append(f"=> no value: a check fails (row at {VALUE_ROW}: {value:.12f}); PS2's row stays in use")
    lines.append("For reference: PS2's value -0.000411191, u 1.75e-04 (ps2_value_output.txt). Every number here is an "
                 "estimate; no printed value is used or compared here.")
    return result, lines


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("row")
    r.add_argument("--omega", type=int, required=True)
    r.add_argument("--omega-f", type=int, required=True)
    r.add_argument("--n", type=int, default=8)
    sub.add_parser("value")
    args = ap.parse_args(argv)
    if args.cmd == "row":
        print(run_row(args.omega, args.omega_f, args.n))
        return
    if VALUE_FILE.exists():
        raise SystemExit(f"{VALUE_FILE} exists: rule PS3 is applied once")
    rows = load_rows()
    result, lines = apply_rule(rows, json.loads(PS2_ROW_FILE.read_text()))
    VALUE_FILE.write_text(json.dumps(result, indent=1) + "\n")
    OUTPUT_FILE.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
