#!/usr/bin/env python3
"""Task W5, run 6: the Q_D spin rows of PYP21 Table 3 for helium 2^3P (3P^o, 3D^o, 3F^o), by rule PS2 (estimates).

    python helium/w5/ps2_qd_rows_p.py rows --omega 10 --omega-d 8 --omega-f 4 --n 8 --out helium/w5/ps2_rows/FILE.json
    python helium/w5/ps2_qd_rows_p.py value          # rule PS2 on helium/w5/ps2_rows/*.json

What is computed (the code: ps_sources.qd_row and its comments). PYP21 (arXiv:2103.01037v2, hea7lamb_v2.tex)
Table 3 has three rows with the spin-spin operator Q_D, labelled Q_D x Q_D with the intermediate families
3P^o, 3D^o and 3F^o. By our D9 parts 1, 2a and 2b, each is (1/(3 pi)) T_X with T_X the traced sum
sum_jki <Q_D^{jk} Psi^i|G|Q_D^{jk} Psi^i> restricted to family X (normalized as sum_i <Psi^i|Psi^i> = 1), and
it enters E_SE^sec twice (Q'_D = 2 Q_D). Q_D is multiplicative, so its source needs no derivative of the state;
the split into families is W3's (el3_p_sym.parts, identity `30`), with the factors 20/3, 6, 1.

Why these rows here. M3 is about the Q_B and Q_C rows, which rule PS1 found at about twice the printed rows
(compare_ps1_output.txt). Two readings fit that: (H1) Table 3 prints those rows at half their labelled sums;
(H2) our normalization of 2^3P rows is twice the paper's. The Q_D rows use the same normalization (the state's
norm, the same quadrature and family conventions) but a different operator. For 2^3S, R3's E_D/pi equals the
printed 3D^e row (NOTES 11c), so the paper's Q_D rows are not halved there. So if these three rows come out
near the printed ones, H2 is unlikely; if near twice them, H2 (or a halving of every row) is back in play.

The sums are plain sums: Q_D Psi behaves like 1/r^2 at the electron coalescence (Psi is odd there), as PS1's
electron-electron parts do, so u has PS1's term for a slow tail.

RULE PS2 (written and pushed before any production row; PREREGISTRATION.md section 2; PS1's form):
  - Production rows, fixed now: quadrature ea_prime.log_rule, double precision, chunk 1500, noise 1e-13
    (seed 20261230); the 2^3P state and the 3P^o family at Omega, 3D^o ('n1') at Omega_D, 3F^o ('111',
    '112') at Omega_F, all on the state's two exponent pairs, both orders:
        (Omega, Omega_D, Omega_F, order) in {(6, 4, 2, 8), (8, 6, 3, 8), (10, 8, 4, 8), (6, 4, 2, 10)}.
    Nothing else counts.
  - Value of each row X: its value at (10, 8, 4, 8).
  - u of each row, added linearly: the basis term, the largest of twice |D10|, 4 |D10| (the 1/Omega tail after
    Omega = 10) and the power-law tail through the three rows at order 8 (PS1's docstring; D8 and D10 are the
    steps from the first to the second and from the second to the third of those rows); twice |V(6, 4, 2, 10)
    - V(6, 4, 2, 8)|; the noise term |row from the perturbed vector - row| at the value's row.
  - Checks; if (1) to (4) fail, the rule gives no value for any row; if (5) fails for a row, that row has none:
    (1) |norm_ratio - 1| <= 1e-6 in every production row;
    (2) the split X = rebuild(T1, T2, T3) holds to 1e-12 (relative) at every point of every production row;
    (3) every T_X is negative in every row (G is negative definite on each family; 2^3P removed from 3P^o);
    (4) the noise term is at most 1 % of |value| for every row;
    (5) D8 and D10 have the same sign and |D10| < 0.776 |D8|, as in PS1's check 6.
A rule that gives no value is not changed afterwards.

Not blind. Known when this rule was written: rule PS1's values and comparison (the Q_B and Q_C rows at 1.81 to
1.98 times the printed ones), the 2^3S Q_D row's agreement (NOTES 11c), and M3's readings. Not looked at: the
three printed Q_D rows of 2^3P. Seen: two trial rows of this code at Omega = 3, Omega_D = 2, Omega_F = 1, order 6
(never used; the second after Q_D's direction was normalized, which changed the split error from 2.4e-3 to
5e-16 and no value in its first nine digits): 3P^o -0.002334, 3D^o -0.0000094, 3F^o -0.000327. The comparison is
a separate script (compare_ps2.py), written and run after this rule's values are pushed.
"""

import argparse
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ps1_spin_rows_p as ps1  # noqa: E402
import ps_sources as ps  # noqa: E402

ROWS_DIR = HERE / "ps2_rows"
VALUE_FILE = HERE / "ps2_value.json"
OUTPUT_FILE = HERE / "ps2_value_output.txt"
PRODUCTION = [(6, 4, 2, 8), (8, 6, 3, 8), (10, 8, 4, 8), (6, 4, 2, 10)]
SEQUENCE = [(6, 4, 2, 8), (8, 6, 3, 8), (10, 8, 4, 8)]
VALUE_ROW = (10, 8, 4, 8)
CHUNK = 1500
NOISE_EPS = 1e-13
ROWS = ("3Po", "3Do", "3Fo")


def row_file(key):
    return ROWS_DIR / f"ps2_O{key[0]}_D{key[1]}_F{key[2]}_n{key[3]}.json"


def run_row(omega, omega_d, omega_f, n, out):
    key = (omega, omega_d, omega_f, n)
    if key not in PRODUCTION:
        raise SystemExit(f"{key} is not a production row of rule PS2")
    data = ps.qd_row(omega, omega_d, omega_f, n=n, chunk=CHUNK, noise_eps=NOISE_EPS)
    data["rule"] = "PS2"
    pathlib.Path(out).write_text(json.dumps(data, indent=1) + "\n")


def load_rows(directory=ROWS_DIR):
    rows = {}
    for key in PRODUCTION:
        f = pathlib.Path(directory) / row_file(key).name
        if not f.exists():
            raise SystemExit(f"missing production row {f.name}: rule PS2 gives no value")
        d = json.loads(f.read_text())
        if (d["omega"], d["omega_d"], d["omega_f"], d["quadrature_n"]) != key or d["chunk"] != CHUNK \
                or d["noise_eps"] != NOISE_EPS:
            raise SystemExit(f"{f.name} is not the production row {key}")
        rows[key] = d
    return rows


def apply_rule(rows):
    checks, lines = {}, []
    lines.append("W5 run 6: rule PS2, the Q_D spin rows of PYP21 Table 3 for 2^3P (plain sums; estimates)")
    lines.append("rows (alpha^7 m, each as its label states, (1/(3 pi)) T_X; each enters E_SE^sec twice):")
    for key in PRODUCTION:
        r = rows[key]
        lines.append(f"  Omega {key[0]} (N {r['N']}), Omega_D {key[1]} (N {r['N_d']}), Omega_F {key[2]} (N {r['N_f']}), "
                     f"order {key[3]}: " + ", ".join(f"{x} {r['rows'][x]['row']:.9f}" for x in ROWS)
                     + f"  ({r['seconds']} s)")
    checks["1_quadrature_norm"] = all(abs(rows[k]["norm_ratio"] - 1) <= 1e-6 for k in PRODUCTION)
    checks["2_split"] = all(rows[k]["split_error"] <= 1e-12 for k in PRODUCTION)
    checks["3_negative"] = all(rows[k]["rows"][x]["T"] < 0 for k in PRODUCTION for x in ROWS)
    value_row = rows[VALUE_ROW]["rows"]
    out = {"rule": "PS2", "rows": {}, "checks": checks}
    small = True
    for x in ROWS:
        v6, v8, v10 = (rows[k]["rows"][x]["row"] for k in SEQUENCE)
        vo = rows[(6, 4, 2, 10)]["rows"][x]["row"]
        d8, d10 = v8 - v6, v10 - v8
        tail, p = ps1.power_tail(v6, v8, v10)
        noise = abs(value_row[x]["row_noise"] - value_row[x]["row"])
        small &= noise <= 0.01 * abs(v10)
        basis = max(2 * abs(d10), 4 * abs(d10), tail if tail is not None else 0.0)
        order = 2 * abs(vo - v6)
        out["rows"][x] = {"value": v10, "u": basis + order + noise, "has_value": tail is not None,
                          "parts": {"basis": basis, "twice_step": 2 * abs(d10), "one_over_omega_tail": 4 * abs(d10),
                                    "power_tail": tail, "power_p": p, "order": order, "noise": noise},
                          "steps": {"D8": d8, "D10": d10}, "sequence": [v6, v8, v10], "order10_at_6": vo}
    checks["4_noise_small"] = bool(small)
    overall = all(checks.values())
    for x in ROWS:
        out["rows"][x]["has_value"] = out["rows"][x]["has_value"] and overall
        if not out["rows"][x]["has_value"]:
            out["rows"][x]["u"] = None
    lines.append("checks: " + ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in checks.items()))
    for x in ROWS:
        r = out["rows"][x]
        pp = r["parts"]
        tail_text = "none" if pp["power_tail"] is None else f"{pp['power_tail']:.2e} at p = {pp['power_p']:.2f}"
        lines.append(f"  {x}: value {r['value']:.9f}, u {r['u']:.2e}" if r["has_value"] else
                     f"  {x}: no value (check 5 or an overall check fails); row at {VALUE_ROW} {r['value']:.9f}")
        lines.append(f"      steps D8 {r['steps']['D8']:+.3e}, D10 {r['steps']['D10']:+.3e}; basis term {pp['basis']:.2e} "
                     f"(2|D10| {pp['twice_step']:.2e}, 4|D10| {pp['one_over_omega_tail']:.2e}, power tail {tail_text}); "
                     f"order {pp['order']:.2e}; noise {pp['noise']:.1e}")
    lines.append("Every number here is an estimate. Not compared with any printed value here (compare_ps2.py does that, after the push).")
    return out, lines


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("rows")
    r.add_argument("--omega", type=int, required=True)
    r.add_argument("--omega-d", type=int, required=True)
    r.add_argument("--omega-f", type=int, required=True)
    r.add_argument("--n", type=int, default=8)
    r.add_argument("--out", required=True)
    sub.add_parser("value")
    args = ap.parse_args()
    if args.cmd == "rows":
        run_row(args.omega, args.omega_d, args.omega_f, args.n, args.out)
    else:
        out, lines = apply_rule(load_rows())
        VALUE_FILE.write_text(json.dumps(out, indent=1) + "\n")
        OUTPUT_FILE.write_text("\n".join(lines) + "\n")
        print("\n".join(lines))


if __name__ == "__main__":
    main()
