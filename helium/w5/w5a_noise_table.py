#!/usr/bin/env python3
"""Task W5, run 26: how the noise term of the S_HR rows grows with the basis (read from committed rows only).

    python helium/w5/w5a_noise_table.py      # writes w5a_noise_table.json and w5a_noise_table_output.txt

Why. Run 25 (NOTES 34h item 2) proposed a sub-task W5a on the DGX Spark: S_HR of 2^3P (rule SP3's route,
sp2_shr_p.sp2_row) and the spin rows (PS1, PS2) on bases Omega = 12 and 14, to shrink the u of 2^3P's
total of the four radiative terms. Before writing such a rule, this script reads what the committed rows
already say about the two things that would decide whether larger bases help:

  * the noise term of each S_HR row: the largest change of the value in three draws when each component
    of the right-hand sides is multiplied by 1 + eps x (standard normal), eps fixed by each rule (SH1 1e-12
    and SP1, SP2, SP3 1e-13 in double precision; SH2 1e-16 in long double). It measures how strongly the
    nearly dependent directions of the basis amplify small errors of the source vectors, and it is a term
    of u in every one of these rules;
  * the u budget of the 2^3P spin rows (PS1, PS2): which term sets u.

Nothing is computed anew: every number is read from helium/w5/{sh1,sh2,sp1,sp2}_rows/*.json and
helium/w5/{ps1,ps2}_value.json, committed in runs 2 to 6. No printed (published) value is used. The ratios
are arithmetic on those rows; the projection to larger Omega in the output is labelled a judgment.
"""

import json
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
OUT_JSON = HERE / "w5a_noise_table.json"
OUT_TXT = HERE / "w5a_noise_table_output.txt"

SERIES = {
    # name: (rows directory, state, arithmetic, form of the value)
    "SH1": ("sh1_rows", "2^3S", "double", "SH1's transformed sum"),
    "SH2": ("sh2_rows", "2^3S", "long double (x86-64, 80-bit)", "SH1's transformed sum"),
    "SP1": ("sp1_rows", "2^3P", "double", "SP1's transformed sum"),
    "SP2/SP3": ("sp2_rows", "2^3P", "double", "the U_p form"),
}


def read_series(directory):
    """{(Omega, order, chunk): row} from one rows directory."""
    rows = {}
    for path in sorted((HERE / directory).glob("*.json")):
        data = json.loads(path.read_text())
        for r in data["rows"] if "rows" in data else [data]:
            rows[(r["omega"], r["quadrature_n"], r["chunk"])] = r
    return rows


def noise_table():
    """Per series: the noise term (largest of the three draws) at each Omega, order 8, largest chunk."""
    table = {}
    for name, (directory, state, arith, form) in SERIES.items():
        rows = read_series(directory)
        per_omega = {}
        for (omega, n, chunk), r in rows.items():
            if n != 8 or "noise_changes" not in r:
                continue
            prev = per_omega.get(omega)
            if prev is None or chunk > prev["chunk"]:
                per_omega[omega] = {"chunk": chunk, "N": r["N"], "noise": max(r["noise_changes"]),
                                    "eps": r.get("noise_eps")}
        omegas = sorted(per_omega)
        steps = []
        for a, b in zip(omegas, omegas[1:]):
            steps.append({"from": a, "to": b, "ratio": per_omega[b]["noise"] / per_omega[a]["noise"]})
        table[name] = {"rows_dir": f"helium/w5/{directory}", "state": state, "arithmetic": arith, "form": form,
                       "by_omega": {str(o): per_omega[o] for o in omegas}, "ratios": steps}
    return table


def spin_budget():
    """Which term sets u in PS1's and PS2's rows (2^3P spin rows)."""
    out = {}
    for rule, fname in (("PS1", "ps1_value.json"), ("PS2", "ps2_value.json")):
        data = json.loads((HERE / fname).read_text())
        out[rule] = data
    return out


def main():
    table = noise_table()
    lines = ["W5 run 26: noise term of the S_HR rows against the basis size, read from committed rows (no new "
             "computation; no published value used)",
             "noise term = largest change of the value in three draws, right-hand sides x (1 + eps x normal); "
             "order 8, largest chunk at each Omega"]
    for name, t in table.items():
        lines.append(f"  {name} ({t['state']}, {t['arithmetic']}, {t['form']}; {t['rows_dir']}):")
        for o, r in t["by_omega"].items():
            lines.append(f"    Omega {o:>2} (N {r['N']:>4}), eps {r['eps'] if r['eps'] is not None else '1e-12 (SH1)'}: "
                         f"noise {r['noise']:.2e}")
        for s in t["ratios"]:
            lines.append(f"    ratio Omega {s['from']} -> {s['to']}: {s['ratio']:.3g}")
    # the factor per two Omega steps, where two steps are on record
    per2 = {}
    for name, t in table.items():
        by = {int(o): r["noise"] for o, r in t["by_omega"].items()}
        for o in sorted(by):
            if o + 2 in by:
                per2.setdefault(name, []).append({"from": o, "to": o + 2, "factor": by[o + 2] / by[o]})
    lines.append("factor per two Omega steps (arithmetic on the rows above):")
    for name, items in per2.items():
        lines.append(f"  {name}: " + ", ".join(f"{i['from']}->{i['to']} x{i['factor']:.3g}" for i in items))
    sp = table["SP2/SP3"]["by_omega"]
    n10 = sp["10"]["noise"]
    f_lo = min(i["factor"] for i in per2["SP2/SP3"] + per2["SP1"])
    f_hi = max(i["factor"] for i in per2["SP2/SP3"] + per2["SP1"])
    proj = {"omega12_double_eps1e-13": [n10 * math.sqrt(f_lo), n10 * math.sqrt(f_hi)],
            "omega14_double_eps1e-13": [n10 * f_lo, n10 * f_hi]}
    lines.append("JUDGMENT, not a result: if the 2^3P noise term keeps growing by the factors seen from Omega 6 to 8 "
                 f"and 8 to 10 (x{f_lo:.3g} to x{f_hi:.3g} per two steps, so the square root per step), the U_p "
                 f"form in double precision with eps 1e-13 would carry a noise term of about "
                 f"{proj['omega12_double_eps1e-13'][0]:.1e} to {proj['omega12_double_eps1e-13'][1]:.1e} at Omega 12 "
                 f"and {proj['omega14_double_eps1e-13'][0]:.1e} to {proj['omega14_double_eps1e-13'][1]:.1e} at "
                 "Omega 14, against rule SP3's whole u of 1.47e-3 at Omega 10.")
    sh1 = table["SH1"]["by_omega"]
    sh2 = table["SH2"]["by_omega"]
    lines.append(f"for comparison, 2^3S: double precision (SH1) went from {sh1['8']['noise']:.1e} at Omega 8 to "
                 f"{sh1['10']['noise']:.1e} at Omega 10; long double with eps 1e-16 (SH2) gave "
                 f"{sh2['10']['noise']:.1e} at Omega 10 and {sh2['12']['noise']:.1e} at Omega 12.")
    budget = spin_budget()
    lines.append("2^3P spin rows: the parts of u (from the committed value files):")
    spin = {}
    for rule, data in budget.items():
        for row, r in data.get("rows", {}).items():
            if not isinstance(r, dict) or r.get("u") is None:
                continue
            parts = r.get("parts", {})
            largest = max((k for k in parts if k not in ("basis", "power_p")), key=lambda k: parts[k])
            spin[f"{rule} {row}"] = {"value": r["value"], "u": r["u"], "parts": parts, "largest_part": largest}
            lines.append(f"  {rule} {row}: value {r['value']:.9f}, u {r['u']:.2e}; largest part {largest} "
                         f"{parts[largest]:.2e} (power p {parts.get('power_p', float('nan')):.3f}); noise "
                         f"{parts.get('noise', float('nan')):.1e}")
    result = {"label": "W5 run 26: read from committed rows only; no new computation; ratios are arithmetic, the "
                       "projection is a judgment", "noise": table, "factor_per_two_steps": per2,
              "projection_judgment": proj, "spin_rows": spin}
    OUT_JSON.write_text(json.dumps(result, indent=1) + "\n")
    OUT_TXT.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
