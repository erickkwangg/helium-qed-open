#!/usr/bin/env python3
"""Task W5, run 65: rule PS4, the 3F^o Q_D spin row of PYP21 Table 3 for helium 2^3P one 3F^o basis further than
rule PS3, at Omega_F = 9 (plain sums, as rules PS2 and PS3; every number from it is an **estimate**).

    OMP_NUM_THREADS=1 python helium/w5/ps4_fo_omega9_p.py row --omega 10 --omega-f 9 --n 8   # one production row
    python helium/w5/ps4_fo_omega9_p.py value                                               # rule PS4, applied once

Why. Rule PS3 (W5 run 64) measured this row on 3F^o bases Omega_F = 4 to 8 at the value row's state (Omega = 10):
the steps shrink slowly (ratios 0.77, 0.79, 0.81) and the local power exponent through three consecutive rows
rises (p = 0.30, 0.41, 0.49), so PS3's u, the power tail through Omega_F = 6, 7, 8 (8.58e-5), probably overstates
what is left (NOTES 73d). Rule S15 (this run) put PS3's row in S_spin of 2^3P, where it is still the largest single
piece of S_spin's u (1.7e-4, counted twice). One more 3F^o basis tests whether p keeps rising. The Omega_F = 9
basis (N_f = 1,320) fits a cloud row: PS3's rows at Omega_F = 7 and 8 took 452 s and 697 s on this CPU model (the
exact matrix build growing about as N_f^2, the 512-bit solve as N_f^3), which puts Omega_F = 9 near 20 minutes and
4 GB. Omega_F = 10 (N_f = 1,716) would be near 30 minutes and 6 GB, at the sandbox's limit, so it is not a row of
this rule.

What is computed. Exactly rule PS3's row (ps3_fo_rows_p.fo_row, imported unchanged: PS2's 3F^o code path with the
same quadrature ea_prime.log_rule, chunk 1500, state, split, projection, exact matrices, 512-bit solve, noise size
1e-13 and noise seed 20261232, and the arb radius of each form). Only the 3F^o basis size is new.

RULE PS4 (written and pushed before any production row; PREREGISTRATION.md section 2; PS3's form):
  - Production rows (Omega of the state, Omega_F, quadrature order), fixed now; nothing else counts:
        the value row:  (10, 9, 8);
        a state step:   (8, 9, 8) against (10, 9, 8).
    Each row once, one thread, with a host record and the process's peak memory. PS3's committed rows (10, 7, 8)
    and (10, 8, 8) (ps3_rows/) complete the sequence; they are read, not rerun.
  - Value: V(10, 9, 8).
  - u, added linearly:
      the basis term, the largest of: twice |D9| (D9 = V(10, 9, 8) - V(10, 8, 8)); 8 |D9|, the remaining tail
        of V = V_inf + c/Omega_F after Omega_F = 9 (PS1's 1/Omega judgment, for steps of one); and the tail
        |c| 9^-p of the power law V = V_inf + c Omega_F^-p through Omega_F = 7, 8, 9 (ps3_fo_rows_p.power_tail,
        unchanged), solved for p > 0;
      the state term, 4 |V(10, 9, 8) - V(8, 9, 8)| (PS1's 1/Omega judgment for a step of two at Omega = 10);
      the order term, PS3's, carried unchanged (2 |V(10, 6, 10) - V(10, 6, 8)| = 1.75e-12, measured at
        Omega_F = 6; not measured again here);
      the noise term, |row from the perturbed source vector - row| at the value row.
  - Checks; if any fails, the rule gives no value:
    (1) |norm_ratio - 1| <= 1e-6 in both production rows (the quadrature gives the state's norm);
    (2) the split X = rebuild(T1, T2, T3) holds to 1e-12 (relative) at every point of both rows;
    (3) T_3Fo < 0 in both rows;
    (4) the noise term is at most 1 % of |value|;
    (5) PS3's inputs: ps3_value.json is rule PS3's with all seven of its checks passing; PS3's committed rows
        (10, 7, 8) and (10, 8, 8) are its sequence's last two values, exactly; the row (10, 9, 8) has the N and the
        energy of PS3's row (10, 8, 8), and the row (8, 9, 8) those of PS3's row (8, 6, 8) (the same states); every
        production row has PS3's chunk, precision, noise size and noise seed;
    (6) the arb radius of every form is at most 1e-20 of its value;
    (7) D8 = V(10, 8, 8) - V(10, 7, 8) and D9 have the same sign and |D9| < (ln(9/8)/ln(8/7)) |D8| = 0.8821 |D8|
        (so that a power law with p > 0 passes through the three rows).
    A rule that gives no value is not changed afterwards.
  - As information (no part of the value or u): D9 and D9/D8; the local power exponent and tail through
    Omega_F = 7, 8, 9 beside PS3's three; the change of value and u from PS3's.
  - Use: PS4 changes no total or table itself. If it gives a value, a later rule, pushed before its values, may
    put PS4's value and u in place of PS3's 3F^o row in the 2^3P assembly (S_spin, the Q_D rows counted twice), as
    rule S15 did with PS3's. If PS4 gives no value, PS3's row stays in use.
  - Forecast, written now and not part of the rule: D9 negative, with D9/D8 between 0.78 and 0.88 (PS3's ratios
    0.77, 0.79, 0.81); the local p through 7, 8, 9 above PS3's last (0.49) and below 0.75; V(10, 9, 8) between
    -4.56e-4 and -4.48e-4; u between 5e-5 and 8.5e-5, so below PS3's 8.58e-5; the state term below 1e-6; each row
    under 30 minutes on one thread.

Not blind. Known when this rule was written: PS3's rows, value, u, steps, ratios and local exponents; PS2's rows;
the printed 3F^o row (Table 3: -0.000495, in table_w5_output.txt) and that PS3's row agrees with it (0.58 U,
table_w5.py in this run); rule S15's values. No 3F^o row beyond Omega_F = 8 had been formed before this rule was
pushed.
"""

import argparse
import json
import math
import pathlib
import resource
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ps3_fo_rows_p as ps3  # noqa: E402  (rule PS3: the row code, the power tail and the host record, unchanged)

VALUE_ROW = (10, 9, 8)
STATE_ROW = (8, 9, 8)
PRODUCTION = [VALUE_ROW, STATE_ROW]
PS3_PREV = ((10, 7, 8), (10, 8, 8))   # PS3's committed rows that complete the sequence
PS3_SAME_STATE = {VALUE_ROW: (10, 8, 8), STATE_ROW: (8, 6, 8)}
PS3_CHECKS = ("1_quadrature_norm", "2_split", "3_negative", "4_noise_small", "5_reproduces_ps2", "6_radius",
              "7_power_law")
P_LIMIT = math.log(9 / 8) / math.log(8 / 7)
RADIUS_TOL = 1e-20
ROWS_DIR = HERE / "ps4_rows"
PS3_ROWS_DIR = HERE / "ps3_rows"
PS3_VALUE_FILE = HERE / "ps3_value.json"
VALUE_FILE = HERE / "ps4_value.json"
OUTPUT_FILE = HERE / "ps4_value_output.txt"


def row_file(key, directory=ROWS_DIR):
    return pathlib.Path(directory) / f"ps4_O{key[0]}_F{key[1]}_n{key[2]}.json"


def run_row(omega, omega_f, n, directory=ROWS_DIR, log=print):
    key = (omega, omega_f, n)
    if key not in PRODUCTION:
        raise SystemExit(f"{key} is not a production row of rule PS4")
    f = row_file(key, directory)
    if f.exists():
        raise SystemExit(f"{f} exists: rule PS4's rows are never rerun")
    f.parent.mkdir(parents=True, exist_ok=True)
    host = ps3.host_record()
    data = ps3.fo_row(omega, omega_f, n=n, log=log)
    data["rule"] = "PS4"
    data["host"] = host
    data["peak_rss_kB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    f.write_text(json.dumps(data, indent=1) + "\n")
    return f


def load_rows(directory=ROWS_DIR):
    rows = {}
    for key in PRODUCTION:
        f = row_file(key, directory)
        if not f.exists():
            raise SystemExit(f"missing production row {f.name}: rule PS4 gives no value")
        d = json.loads(f.read_text())
        if (d["omega"], d["omega_f"], d["quadrature_n"]) != key or d.get("rule") != "PS4":
            raise SystemExit(f"{f.name} is not the production row {key} of rule PS4")
        rows[key] = d
    return rows


def load_ps3(directory=PS3_ROWS_DIR, value_file=PS3_VALUE_FILE):
    """PS3's value file and its committed rows (10, 7, 8), (10, 8, 8) and (8, 6, 8)."""
    keys = set(PS3_PREV) | set(PS3_SAME_STATE.values())
    rows = {k: json.loads(ps3.row_file(k, directory).read_text()) for k in keys}
    return json.loads(pathlib.Path(value_file).read_text()), rows


def apply_rule(rows, ps3_value, ps3_rows):
    """Rule PS4 on its two rows and PS3's committed value and rows. Returns (result, lines)."""
    checks, lines = {}, []
    lines.append("W5 run 65: rule PS4, the 3F^o Q_D spin row of PYP21 Table 3 for 2^3P at Omega_F = 9 "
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
    value = rows[VALUE_ROW]["row"]
    noise = abs(rows[VALUE_ROW]["row_noise"] - value)
    checks["4_noise_small"] = noise <= 0.01 * abs(value)
    c3 = ps3_value.get("checks", {})
    seq3 = ps3_value.get("sequence", [])
    ok5 = (ps3_value.get("rule") == "PS3" and sorted(c3) == sorted(PS3_CHECKS) and all(c3[k] is True for k in PS3_CHECKS)
           and len(seq3) == 5 and [ps3_rows[k]["row"] for k in PS3_PREV] == seq3[-2:])
    for key, ref in PS3_SAME_STATE.items():
        r, q = rows[key], ps3_rows[ref]
        ok5 = ok5 and r["N"] == q["N"] and r["E"] == q["E"] and r["omega"] == q["omega"]
    ok5 = ok5 and all(rows[k]["chunk"] == ps3.CHUNK and rows[k]["prec"] == ps3.PREC
                      and rows[k]["noise_eps"] == ps3.NOISE_EPS and rows[k]["noise_seed"] == ps3.NOISE_SEED
                      for k in PRODUCTION)
    checks["5_ps3_inputs"] = bool(ok5)
    radius = max(max(rows[k]["radius_rel"]) for k in PRODUCTION)
    checks["6_radius"] = radius <= RADIUS_TOL
    v7, v8 = (ps3_rows[k]["row"] for k in PS3_PREV)
    d8, d9 = v8 - v7, value - v8
    checks["7_power_law"] = bool(d8 != 0 and d9 / d8 > 0 and abs(d9) < P_LIMIT * abs(d8))
    tail, p = ps3.power_tail((7, 8, 9), (v7, v8, value))
    basis = max(2 * abs(d9), 8 * abs(d9), tail if tail is not None else 0.0)
    state = 4 * abs(value - rows[STATE_ROW]["row"])
    order = ps3_value["parts"]["order"]
    overall = all(checks.values())
    u = basis + state + order + noise
    local_p = dict(ps3_value.get("local_power", {}))
    local_p["7-8-9"] = {"tail": tail, "p": p}
    result = {"rule": "PS4", "checks": checks, "has_value": overall,
              "value": value if overall else None, "u": u if overall else None,
              "row_at_value_row": value,
              "parts": {"basis": basis, "twice_step": 2 * abs(d9), "one_over_omega_tail": 8 * abs(d9),
                        "power_tail": tail, "power_p": p, "state": state, "order": order, "noise": noise},
              "steps": {"D8": d8, "D9": d9}, "step_ratio_D9_D8": d9 / d8 if d8 else None,
              "local_power": local_p, "max_radius_rel": radius, "sequence": seq3 + [value],
              "ps3_value": {"value": ps3_value.get("value"), "u": ps3_value.get("u")},
              "change_from_ps3": {"value": value - ps3_value["value"] if overall else None,
                                  "u": u - ps3_value["u"] if overall else None}}
    lines.append("checks: " + ", ".join(f"{k} {'pass' if ok else 'FAIL'}" for k, ok in checks.items()))
    lines.append(f"  check 6: largest arb radius / |form| = {radius:.1e}")
    lines.append("3F^o sequence at Omega = 10, order 8 (Omega_F 4 to 8: PS3's rows; 9: this rule's): " +
                 ", ".join(f"{x:.12f}" for x in result["sequence"]))
    lines.append(f"  steps: D8 {d8:+.4e} (PS3's), D9 {d9:+.4e}; D9/D8 {d9 / d8:.4f}")
    lines.append("  local power laws: " + ", ".join(
        f"{k}: " + ("none" if d["p"] is None else f"p {d['p']:.3f}, tail {d['tail']:.3e}") for k, d in local_p.items()))
    tail_text = "none" if tail is None else f"{tail:.3e} at p = {p:.3f}"
    lines.append(f"  basis term {basis:.3e} (2|D9| {2 * abs(d9):.3e}, 8|D9| {8 * abs(d9):.3e}, power tail {tail_text}); "
                 f"state term {state:.3e}; order term {order:.3e} (PS3's); noise {noise:.1e}")
    if overall:
        lines.append(f"=> 3F^o (Q_D): value {value:.12f}, u {u:.3e} (rule PS4); PS3's: {ps3_value['value']:.12f}, "
                     f"u {ps3_value['u']:.3e}")
    else:
        lines.append(f"=> no value: a check fails (row at {VALUE_ROW}: {value:.12f}); PS3's row stays in use")
    lines.append("Every number here is an estimate; no printed value is used or compared here.")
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
        raise SystemExit(f"{VALUE_FILE} exists: rule PS4 is applied once")
    rows = load_rows()
    ps3_value, ps3_rows = load_ps3()
    result, lines = apply_rule(rows, ps3_value, ps3_rows)
    VALUE_FILE.write_text(json.dumps(result, indent=1) + "\n")
    OUTPUT_FILE.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
