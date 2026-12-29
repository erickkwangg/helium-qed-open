#!/usr/bin/env python3
"""Task W5, run 6: the Q_B and Q_C spin rows of PYP21 Table 3 for helium 2^3P, by rule PS1 (estimates).

    python helium/w5/ps1_spin_rows_p.py rows --omega 8 --omega-d 6 --n 8 --out helium/w5/ps1_rows/FILE.json
    python helium/w5/ps1_spin_rows_p.py rows --omega 6 --omega-d 4 --n 8 --hermiticity --out ...
    python helium/w5/ps1_spin_rows_p.py value          # rule PS1 on helium/w5/ps1_rows/*.json

What is computed (the method and its normalization: the docstring of ps_sources.py). PYP21
(arXiv:2103.01037v2, hea7lamb_v2.tex) Table 3 labels four rows of 2^3P with the operators Q_B and Q_C:
3P^o and 3D^o (Q'_B x Q_B) and 1P^o and 1D^o (Q'_C x Q_C). By our D9 parts 1 and 2b (d9_spin_traces.py,
d9_row_split.py; both pushed and compared in run 1), each of these rows, as its label states, is

    row X = (f/pi) T_X,    f = 2/3 (Q_B rows), 1/3 (Q_C rows),

with T_X the traced second-order sum sum_ji <Q'^j Psi^i|G|Q^j Psi^i> restricted to family X and
normalized as sum_i <Psi^i|Psi^i> = 1 (G' with 2^3P excluded for 3P^o). Their sum is the Q_B and Q_C part
of E_SE^sec in the derived formula, where each of these rows enters once (NOTES 10c). M3 for 2^3P is the
question whether Table 3 prints these rows at the sums their labels state, or at half of them (as our
rule SO1 found for Table 2's 3P^e and 1P^e rows of 2^3S; NOTES 11d).

The sums here are **plain** sums: the operators act on the state at the quadrature points and the source
is projected on each family's basis; no transformation removes the 1/r_a^2 and 1/r^2 behaviour of the
sources at the nucleus and at the electron coalescence, so the sums converge slowly (as R3's plain sums
of E'_A did, a source of the same kind). That is why u below has a term for a slow tail. A transformed
sum, like SO1's for 2^3S, would need a U for a P-state reference that does not exist yet.

RULE PS1 (written and pushed before any production row; PREREGISTRATION.md section 2):
  - Production rows, fixed now: quadrature ea_prime.log_rule, double precision, chunk 1500, noise size
    1e-13 (seed 20261229), the 2^3P state and the 3P^o and 1P^o families at Omega, the 3D^o and 1D^o
    families at Omega_D (odd_states kind 'n1' on the state's two exponent pairs, both orders):
        (Omega, Omega_D, order) in {(6, 4, 8) with the Hermiticity route, (8, 6, 8), (10, 8, 8), (6, 4, 10)}.
    Nothing else counts.
  - Value of each row X: its value at (10, 8, 8). The sum of the four rows: the sum of the four values.
  - u of each row, added linearly:
      the basis term, the largest of: twice |D10| (D10 = V(10, 8, 8) - V(8, 6, 8)); 4 |D10|, the
        remaining tail of a sequence V = V_inf + c/Omega after Omega = 10; and the tail |c| 10^-p of the
        power law V = V_inf + c Omega^-p through the three rows Omega = 6, 8, 10 (order 8), solved for p > 0.
        The 1/Omega term is a judgment: the plain sums of S_HR(2^3S), whose sources are singular in the
        same way (189.852, 193.076, 195.154, 196.612 at Omega = 6, 8, 10, 12; SH1's and SH2's rows, NOTES
        12c and 12e), approach SH2's transformed value (203.051) with gaps falling about as 1/Omega
        (local exponents 0.97, 1.05, 1.12), so twice the last step would not cover them;
      twice |V(6, 4, 10) - V(6, 4, 8)| (the quadrature order);
      the noise term, |row from the perturbed source vectors - row| at the value's row;
      half the |asymmetry| (Q' x Q against Q x Q') at the value's row.
    u of the sum: the sum of the four u.
  - Checks; if (1) to (5) fail, the rule gives no value for any row; if (6) fails for a row, that row
    and the sum have no value:
    (1) the quadrature gives the state's exact norm, |norm_ratio - 1| <= 1e-6, in every production row;
    (2) at (6, 4, 8) the 3P^o source vectors by the Hermiticity route equal the direct ones,
        max |difference| <= 1e-6 x max |vector|;
    (3) Cauchy-Schwarz, (Q' x Q)^2 <= (Q x Q)(Q' x Q') for every family in every row (G is negative
        definite on each family; for 3P^o after the reference is removed);
    (4) every diagonal form Q x Q and Q' x Q' is negative in every row;
    (5) the noise term and the half asymmetry are each at most 1 % of |value| for every row;
    (6) for each row, D8 = V(8, 6, 8) - V(6, 4, 8) and D10 have the same sign and |D10| < 0.776 |D8| (so
        that a power law with p > 0 passes through the three rows; 0.776 = ln(10/8)/ln(8/6) is p -> 0).
A rule that gives no value is not changed afterwards; a new rule would say which rows it knew.

Not blind. Known when this rule was written: the printed sum of these four rows, -0.037201 (C0's
arithmetic, NOTES 10c), and M3's two readings (this sum as printed, or twice it); not the four printed
rows one by one. Also seen: two trial rows of this code at Omega = 3, Omega_D = 2, quadrature order 6
(never used; to time the code and test it): 3P^o -0.011782, 3D^o -0.000867, 1P^o -0.055820, 1D^o
-0.000175, sum -0.068644, which I compared in my head with the printed sum: about 0.92 times twice it.
The comparison itself is a separate script (compare_ps1.py), written and run after this rule's values
are pushed.
"""

import argparse
import json
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ps_sources as ps  # noqa: E402

ROWS_DIR = HERE / "ps1_rows"
VALUE_FILE = HERE / "ps1_value.json"
OUTPUT_FILE = HERE / "ps1_value_output.txt"

# Production rows of rule PS1: (Omega, Omega_D, order) -> Hermiticity route on/off
PRODUCTION = {(6, 4, 8): True, (8, 6, 8): False, (10, 8, 8): False, (6, 4, 10): False}
VALUE_ROW = (10, 8, 8)
CHUNK = 1500
NOISE_EPS = 1e-13
ROWS = ("3Po", "3Do", "1Po", "1Do")
P_LIMIT = math.log(10 / 8) / math.log(8 / 6)


def row_file(key):
    return ROWS_DIR / f"ps1_O{key[0]}_D{key[1]}_n{key[2]}.json"


def run_row(omega, omega_d, n, hermiticity, out):
    key = (omega, omega_d, n)
    if key not in PRODUCTION or PRODUCTION[key] != hermiticity:
        raise SystemExit(f"{key} with Hermiticity {hermiticity} is not a production row of rule PS1")
    data = ps.row(omega, omega_d, n=n, chunk=CHUNK, hermiticity=hermiticity, noise_eps=NOISE_EPS)
    data["rule"] = "PS1"
    pathlib.Path(out).write_text(json.dumps(data, indent=1) + "\n")


def load_rows(directory=ROWS_DIR):
    rows = {}
    for key in PRODUCTION:
        f = pathlib.Path(directory) / row_file(key).name
        if not f.exists():
            raise SystemExit(f"missing production row {f.name}: rule PS1 gives no value")
        d = json.loads(f.read_text())
        if (d["omega"], d["omega_d"], d["quadrature_n"]) != key or d["chunk"] != CHUNK or d["noise_eps"] != NOISE_EPS:
            raise SystemExit(f"{f.name} is not the production row {key}")
        rows[key] = d
    return rows


def power_tail(v6, v8, v10):
    """|c| 10^-p for V = V_inf + c Omega^-p through (6, v6), (8, v8), (10, v10); None if no p > 0 fits."""
    d8, d10 = v8 - v6, v10 - v8
    if d8 == 0 or d10 / d8 <= 0 or d10 / d8 >= P_LIMIT:
        return None, None
    rho = d10 / d8

    def ratio(p):
        return (10**-p - 8**-p) / (8**-p - 6**-p)

    lo, hi = 1e-9, 60.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if ratio(mid) > rho:
            lo = mid
        else:
            hi = mid
    p = 0.5 * (lo + hi)
    c = d10 / (10**-p - 8**-p)
    return abs(c) * 10**-p, p


def apply_rule(rows):
    checks, lines = {}, []
    lines.append("W5 run 6: rule PS1, the Q_B and Q_C spin rows of PYP21 Table 3 for 2^3P (plain sums; estimates)")
    lines.append("rows (alpha^7 m, each as its label states, with the derived prefactor (f/pi)):")
    for key in PRODUCTION:
        r = rows[key]
        lines.append(f"  Omega {key[0]} (N {r['N']}), Omega_D {key[1]} (N {r['N_d']}), order {key[2]}: "
                     + ", ".join(f"{x} {r['rows'][x]['row']:.9f}" for x in ROWS)
                     + f"  ({r['seconds']} s)")
    # (1) quadrature norm
    checks["1_quadrature_norm"] = all(abs(rows[k]["norm_ratio"] - 1) <= 1e-6 for k in PRODUCTION)
    # (2) Hermiticity route
    h = rows[(6, 4, 8)]
    checks["2_hermiticity"] = (h["hermiticity_max_dev"] is not None
                               and h["hermiticity_max_dev"] <= 1e-6 * h["hermiticity_scale"])
    # (3), (4) Cauchy-Schwarz and signs of the diagonal forms
    cs, neg = True, True
    for k in PRODUCTION:
        for x in ROWS:
            f = rows[k]["rows"][x]
            cs &= f["QpQ"] ** 2 <= f["QQ"] * f["QpQp"] * (1 + 1e-12)
            neg &= f["QQ"] < 0 and f["QpQp"] < 0
    checks["3_cauchy_schwarz"], checks["4_negative_diagonals"] = bool(cs), bool(neg)
    value_row = rows[VALUE_ROW]["rows"]
    out = {"rule": "PS1", "rows": {}, "checks": checks}
    small = True
    for x in ROWS:
        v6, v8, v10 = (rows[(o, d, 8)]["rows"][x]["row"] for o, d in ((6, 4), (8, 6), (10, 8)))
        v6o10 = rows[(6, 4, 10)]["rows"][x]["row"]
        d8, d10 = v8 - v6, v10 - v8
        tail, p = power_tail(v6, v8, v10)
        noise = abs(value_row[x]["row_noise"] - value_row[x]["row"])
        half_asym = 0.5 * abs(value_row[x]["asymmetry"])
        small &= noise <= 0.01 * abs(v10) and half_asym <= 0.01 * abs(v10)
        ok6 = tail is not None
        basis = max(2 * abs(d10), 4 * abs(d10), tail if tail is not None else 0.0)
        order = 2 * abs(v6o10 - v6)
        u = basis + order + noise + half_asym
        out["rows"][x] = {"value": v10, "u": u if ok6 else None, "has_value": ok6,
                          "parts": {"basis": basis, "twice_step": 2 * abs(d10), "one_over_omega_tail": 4 * abs(d10),
                                    "power_tail": tail, "power_p": p, "order": order, "noise": noise,
                                    "half_asymmetry": half_asym},
                          "steps": {"D8": d8, "D10": d10}, "sequence": [v6, v8, v10], "order10_at_6": v6o10}
    checks["5_noise_and_asymmetry_small"] = bool(small)
    overall = all(checks.values())
    for x in ROWS:
        out["rows"][x]["has_value"] = out["rows"][x]["has_value"] and overall
        if not out["rows"][x]["has_value"]:
            out["rows"][x]["u"] = None
    have_sum = all(out["rows"][x]["has_value"] for x in ROWS)
    out["sum"] = {"value": sum(out["rows"][x]["value"] for x in ROWS),
                  "u": sum(out["rows"][x]["u"] for x in ROWS) if have_sum else None, "has_value": have_sum}
    lines.append("checks: " + ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in checks.items()))
    for x in ROWS:
        r = out["rows"][x]
        pp = r["parts"]
        lines.append(f"  {x}: value {r['value']:.9f}, u {r['u']:.2e}" if r["has_value"] else
                     f"  {x}: no value (check 6 or an overall check fails); row at (10, 8, 8) {r['value']:.9f}")
        tail_text = "none" if pp["power_tail"] is None else f"{pp['power_tail']:.2e} at p = {pp['power_p']:.2f}"
        lines.append(f"      steps D8 {r['steps']['D8']:+.3e}, D10 {r['steps']['D10']:+.3e}; basis term {pp['basis']:.2e} "
                     f"(2|D10| {pp['twice_step']:.2e}, 4|D10| {pp['one_over_omega_tail']:.2e}, power tail {tail_text}); "
                     f"order {pp['order']:.2e}; noise {pp['noise']:.1e}; half asymmetry {pp['half_asymmetry']:.1e}")
    s = out["sum"]
    lines.append(f"  sum of the four rows (the Q_B and Q_C part of E_SE^sec by the derived formula): "
                 + (f"{s['value']:.9f}, u {s['u']:.2e}" if s["has_value"] else f"no value ({s['value']:.9f})"))
    lines.append("Every number here is an estimate. Not compared with any printed value here (compare_ps1.py does that, after the push).")
    return out, lines


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("rows")
    r.add_argument("--omega", type=int, required=True)
    r.add_argument("--omega-d", type=int, required=True)
    r.add_argument("--n", type=int, default=8)
    r.add_argument("--hermiticity", action="store_true")
    r.add_argument("--out", required=True)
    sub.add_parser("value")
    args = ap.parse_args()
    if args.cmd == "rows":
        run_row(args.omega, args.omega_d, args.n, args.hermiticity, args.out)
    else:
        out, lines = apply_rule(load_rows())
        VALUE_FILE.write_text(json.dumps(out, indent=1) + "\n")
        OUTPUT_FILE.write_text("\n".join(lines) + "\n")
        print("\n".join(lines))


if __name__ == "__main__":
    main()
