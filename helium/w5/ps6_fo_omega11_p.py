#!/usr/bin/env python3
"""Task W5, run 66: rule PS6, the 3F^o Q_D spin row of PYP21 Table 3 for helium 2^3P one 3F^o basis further than
rule PS5, at Omega_F = 11 (plain sums, as rules PS2 to PS5; every number from it is an **estimate**).

    OMP_NUM_THREADS=1 python helium/w5/ps6_fo_omega11_p.py row --omega 10 --omega-f 11 --n 8   # the production row
    python helium/w5/ps6_fo_omega11_p.py value                                                # rule PS6, applied once

Why. Rule PS5 (W5 run 65) took the row to Omega_F = 10: every check passed, the step ratio was 0.836 and the local
power exponent through three consecutive rows rose again (0.30, 0.41, 0.49, 0.55, 0.61), so its u (the power tail
through Omega_F = 8, 9, 10, 5.97e-5) is probably on the safe side, if the exponent keeps rising. Whether it does is
the question this row asks: through Omega_F = 9, 10, 11 a power law with p = 0.61 has the step ratio
(11^-p - 10^-p)/(10^-p - 9^-p) = 0.850, so the local exponent rises again only if D11/D10 < 0.850, and the ratios
so far (0.77, 0.79, 0.81, 0.82, 0.84) put the next one near 0.85. PS5's row took 825 s alone (peak 5.8 GB); the
matrices grow as N_f^2 and the solve as N_f^3, which puts one Omega_F = 11 row (N_f = 2,184) near 23 minutes and
9.4 GB on this CPU model; it fits a cloud row alone. Rule S16 (this run) put PS5's row in S_spin.

What is computed. Exactly rule PS3's row (ps3_fo_rows_p.fo_row, imported unchanged, as rules PS4 and PS5 used it).
Only the 3F^o basis size is new.

RULE PS6 (written and pushed before its production row; PREREGISTRATION.md section 2; PS5's form):
  - Production row (Omega of the state, Omega_F, quadrature order), fixed now; nothing else counts: (10, 11, 8).
    Once, one thread, with a host record and the process's peak memory. PS5's committed row (10, 10, 8) and PS4's
    committed row (10, 9, 8) complete the sequence; they are read, not rerun.
  - Value: V(10, 11, 8).
  - u, added linearly:
      the basis term, the largest of: twice |D11| (D11 = V(10, 11, 8) - V(10, 10, 8)); 10 |D11|, the remaining
        tail of V = V_inf + c/Omega_F after Omega_F = 11 (PS1's 1/Omega judgment, for steps of one); and the tail
        |c| 11^-p of the power law V = V_inf + c Omega_F^-p through Omega_F = 9, 10, 11
        (ps3_fo_rows_p.power_tail, unchanged), solved for p > 0;
      the state term, PS5's, carried unchanged (PS4's 4 |V(10, 9, 8) - V(8, 9, 8)| = 4.17e-9, measured at
        Omega_F = 9; not measured again here);
      the order term, PS5's, carried unchanged (PS3's 1.75e-12, measured at Omega_F = 6);
      the noise term, |row from the perturbed source vector - row| at the value row.
  - Checks; if any fails, the rule gives no value:
    (1) |norm_ratio - 1| <= 1e-6 in the production row;
    (2) the split X = rebuild(T1, T2, T3) holds to 1e-12 (relative) at every point of the row;
    (3) T_3Fo < 0;
    (4) the noise term is at most 1 % of |value|;
    (5) the inputs: ps5_value.json is rule PS5's with all seven of its checks passing; PS4's committed row
        (10, 9, 8) and PS5's committed row (10, 10, 8) are the last two values of PS5's sequence, exactly; the row
        (10, 11, 8) has the N and the energy of PS5's row (10, 10, 8) (the same state) and PS3's chunk, precision,
        noise size and noise seed;
    (6) the arb radius of every form is at most 1e-20 of its value;
    (7) D10 = V(10, 10, 8) - V(10, 9, 8) and D11 have the same sign and
        |D11| < (ln(11/10)/ln(10/9)) |D10| = 0.9046 |D10| (so that a power law with p > 0 passes through the three
        rows).
    A rule that gives no value is not changed afterwards.
  - As information (no part of the value or u): D11 and D11/D10; the local power exponent and tail through
    Omega_F = 9, 10, 11 beside the earlier five; whether the exponent rose again; the change of value and u from
    PS5's.
  - Use: PS6 changes no total or table itself. If it gives a value, a later rule, pushed before its values, may
    put PS6's value and u in place of PS5's 3F^o row in the 2^3P assembly (S_spin, the Q_D rows counted twice;
    the row rule S16 uses), as S16 did with PS5's. If PS6 gives no value, PS5's row stays the one in use.
  - Forecast, written now and not part of the rule: D11 negative, with D11/D10 between 0.82 and 0.88; the local
    p through 9, 10, 11 between 0.45 and 0.8, most likely a little above 0.61 (about 0.63, from a ratio near
    0.848), but it may fall: a ratio above 0.850 would mean the exponent stopped rising and the power tail would
    then exceed PS5's; V(10, 11, 8) between -4.575e-4 and -4.565e-4; u between 3e-5 and 8e-5, most likely about
    5.4e-5, a little below PS5's 5.97e-5; the row under 30 minutes on one thread and under 11 GB.

Not blind. Known when this rule was written: PS3's, PS4's and PS5's rows, values, u, steps and local exponents
(PS5's output); PS2's rows; the printed 3F^o row (Table 3: -0.000495) and that PS3's row agrees with it (0.58 U,
table_w5.py, run 65); rule S16's values (this run). No 3F^o row beyond Omega_F = 10 had been formed before this
rule was pushed.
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
import ps4_fo_omega9_p as ps4  # noqa: E402  (rule PS4: its committed row)
import ps5_fo_omega10_p as ps5  # noqa: E402  (rule PS5: its committed row and value)

VALUE_ROW = (10, 11, 8)
PRODUCTION = [VALUE_ROW]
PREV = ((10, 9, 8), (10, 10, 8))   # PS4's and PS5's committed rows that complete the sequence
PS5_CHECKS = ("1_quadrature_norm", "2_split", "3_negative", "4_noise_small", "5_inputs", "6_radius",
              "7_power_law")
P_LIMIT = math.log(11 / 10) / math.log(10 / 9)
RADIUS_TOL = 1e-20
ROWS_DIR = HERE / "ps6_rows"
VALUE_FILE = HERE / "ps6_value.json"
OUTPUT_FILE = HERE / "ps6_value_output.txt"


def row_file(key, directory=ROWS_DIR):
    return pathlib.Path(directory) / f"ps6_O{key[0]}_F{key[1]}_n{key[2]}.json"


def run_row(omega, omega_f, n, directory=ROWS_DIR, log=print):
    key = (omega, omega_f, n)
    if key not in PRODUCTION:
        raise SystemExit(f"{key} is not a production row of rule PS6")
    f = row_file(key, directory)
    if f.exists():
        raise SystemExit(f"{f} exists: rule PS6's row is never rerun")
    f.parent.mkdir(parents=True, exist_ok=True)
    host = ps3.host_record()
    data = ps3.fo_row(omega, omega_f, n=n, log=log)
    data["rule"] = "PS6"
    data["host"] = host
    data["peak_rss_kB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    f.write_text(json.dumps(data, indent=1) + "\n")
    return f


def load_rows(directory=ROWS_DIR):
    rows = {}
    for key in PRODUCTION:
        f = row_file(key, directory)
        if not f.exists():
            raise SystemExit(f"missing production row {f.name}: rule PS6 gives no value")
        d = json.loads(f.read_text())
        if (d["omega"], d["omega_f"], d["quadrature_n"]) != key or d.get("rule") != "PS6":
            raise SystemExit(f"{f.name} is not the production row {key} of rule PS6")
        rows[key] = d
    return rows


def load_inputs():
    """PS5's value file, PS4's committed row (10, 9, 8) and PS5's committed row (10, 10, 8)."""
    prev = {(10, 9, 8): json.loads(ps4.row_file((10, 9, 8)).read_text()),
            (10, 10, 8): json.loads(ps5.row_file((10, 10, 8)).read_text())}
    return json.loads(ps5.VALUE_FILE.read_text()), prev


def apply_rule(rows, ps5_value, prev):
    """Rule PS6 on its row, PS5's committed value and the two committed rows before it. Returns (result, lines)."""
    checks, lines = {}, []
    lines.append("W5 run 66: rule PS6, the 3F^o Q_D spin row of PYP21 Table 3 for 2^3P at Omega_F = 11 "
                 "(plain sums; estimates)")
    lines.append("row (alpha^7 m, as the label states, (1/(3 pi)) T_3Fo; it enters E_SE^sec twice):")
    r = rows[VALUE_ROW]
    lines.append(f"  Omega {VALUE_ROW[0]} (N {r['N']}), Omega_F {VALUE_ROW[1]} (N_f {r['N_f']}), order {VALUE_ROW[2]}: "
                 f"{r['row']:.12f}  (noise row {r['row_noise']:.12f}; norm {r['norm_ratio'] - 1:+.1e}, "
                 f"split {r['split_error']:.1e}, radius {max(r['radius_rel']):.1e}; {r['seconds']} s, "
                 f"peak {r.get('peak_rss_kB', 0) / 1e6:.2f} GB)")
    checks["1_quadrature_norm"] = abs(r["norm_ratio"] - 1) <= 1e-6
    checks["2_split"] = r["split_error"] <= 1e-12
    checks["3_negative"] = r["T"] < 0
    value = r["row"]
    noise = abs(r["row_noise"] - value)
    checks["4_noise_small"] = noise <= 0.01 * abs(value)
    c5 = ps5_value.get("checks", {})
    seq5 = ps5_value.get("sequence", [])
    q = prev[(10, 10, 8)]
    ok5 = (ps5_value.get("rule") == "PS5" and sorted(c5) == sorted(PS5_CHECKS) and all(c5[k] is True for k in PS5_CHECKS)
           and len(seq5) == 7 and [prev[k]["row"] for k in PREV] == seq5[-2:]
           and r["N"] == q["N"] and r["E"] == q["E"] and r["omega"] == q["omega"]
           and r["chunk"] == ps3.CHUNK and r["prec"] == ps3.PREC and r["noise_eps"] == ps3.NOISE_EPS
           and r["noise_seed"] == ps3.NOISE_SEED)
    checks["5_inputs"] = bool(ok5)
    radius = max(r["radius_rel"])
    checks["6_radius"] = radius <= RADIUS_TOL
    v9, v10 = (prev[k]["row"] for k in PREV)
    d10, d11 = v10 - v9, value - v10
    checks["7_power_law"] = bool(d10 != 0 and d11 / d10 > 0 and abs(d11) < P_LIMIT * abs(d10))
    tail, p = ps3.power_tail((9, 10, 11), (v9, v10, value))
    basis = max(2 * abs(d11), 10 * abs(d11), tail if tail is not None else 0.0)
    state = ps5_value["parts"]["state"]
    order = ps5_value["parts"]["order"]
    overall = all(checks.values())
    u = basis + state + order + noise
    local_p = dict(ps5_value.get("local_power", {}))
    p_prev = local_p.get("8-9-10", {}).get("p")
    local_p["9-10-11"] = {"tail": tail, "p": p}
    rose = (p is not None and p_prev is not None and p > p_prev)
    result = {"rule": "PS6", "checks": checks, "has_value": overall,
              "value": value if overall else None, "u": u if overall else None,
              "row_at_value_row": value,
              "parts": {"basis": basis, "twice_step": 2 * abs(d11), "one_over_omega_tail": 10 * abs(d11),
                        "power_tail": tail, "power_p": p, "state": state, "order": order, "noise": noise},
              "steps": {"D10": d10, "D11": d11}, "step_ratio_D11_D10": d11 / d10 if d10 else None,
              "local_power": local_p, "local_power_rose": rose, "max_radius_rel": radius,
              "sequence": seq5 + [value],
              "ps5_value": {"value": ps5_value.get("value"), "u": ps5_value.get("u")},
              "change_from_ps5": {"value": value - ps5_value["value"] if overall else None,
                                  "u": u - ps5_value["u"] if overall else None}}
    lines.append("checks: " + ", ".join(f"{k} {'pass' if ok else 'FAIL'}" for k, ok in checks.items()))
    lines.append(f"  check 6: largest arb radius / |form| = {radius:.1e}")
    lines.append("3F^o sequence at Omega = 10, order 8 (Omega_F 4 to 8: PS3's rows; 9: PS4's; 10: PS5's; 11: this "
                 "rule's): " + ", ".join(f"{x:.12f}" for x in result["sequence"]))
    lines.append(f"  steps: D10 {d10:+.4e} (PS5's), D11 {d11:+.4e}; D11/D10 {d11 / d10:.4f}")
    lines.append("  local power laws: " + ", ".join(
        f"{k}: " + ("none" if d["p"] is None else f"p {d['p']:.3f}, tail {d['tail']:.3e}") for k, d in local_p.items()))
    lines.append(f"  the local exponent rose again (information): {rose}")
    tail_text = "none" if tail is None else f"{tail:.3e} at p = {p:.3f}"
    lines.append(f"  basis term {basis:.3e} (2|D11| {2 * abs(d11):.3e}, 10|D11| {10 * abs(d11):.3e}, power tail "
                 f"{tail_text}); state term {state:.3e} (PS5's, PS4's measurement); order term {order:.3e} (PS3's); "
                 f"noise {noise:.1e}")
    if overall:
        lines.append(f"=> 3F^o (Q_D): value {value:.12f}, u {u:.3e} (rule PS6); PS5's: {ps5_value['value']:.12f}, "
                     f"u {ps5_value['u']:.3e}")
    else:
        lines.append(f"=> no value: a check fails (row at {VALUE_ROW}: {value:.12f}); PS5's row stays the one in use")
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
        raise SystemExit(f"{VALUE_FILE} exists: rule PS6 is applied once")
    rows = load_rows()
    ps5_value, prev = load_inputs()
    result, lines = apply_rule(rows, ps5_value, prev)
    VALUE_FILE.write_text(json.dumps(result, indent=1) + "\n")
    OUTPUT_FILE.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
