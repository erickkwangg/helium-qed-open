#!/usr/bin/env python3
"""Task W5, run 90: the steps of the 3P^o (Q_B) row of 2^3P and of its unit forms in the state basis Omega, with
stage D13's log term U_L in u_E and without it (PT1's u), from scratch trials of ul_trial_p.py's trial-po command
(estimates; a reading of trials, not a rule and not a row in use).

    python helium/w5/ul_trial_po_summary.py    # writes ul_trial_po_summary.json and ul_trial_po_summary_output.txt

Why (NOTES 98e, 98h item 4). Run 89 found that U_L makes each step of T(E, E) and of the 3D^o (Q_B) row about a
fifth smaller, without making the steps fall faster. PT10's 3P^o (Q_B) row, the largest part of S_spin's u, has the
same slow electron-electron unit; this asks whether U_L acts the same way there.

One set, at rule PT1's sizes: state Omega = 6, 8, 10 (the intermediate 3P^o states in the state's own basis, as in
PT1), quadrature order 8. With U_L: ul_trials_po/ul_po_O{6,8,10}_n8.json, made in this run by the committed tool
(023cce3). Without U_L: rule PT1's committed production rows (pt1_rows/, the same code and settings; pinned here by
SHA-256). For each variant and for each of T(N, N), T(N, E), T(E, E) of the 3P^o (Q_B) family's variant 'full'
(transformed), the plain T(E, E), the 'full' 3P^o row and the plain 3P^o row: the values, the two steps (Omega 6 -> 8
-> 10), their ratio rho = |second/first| and, as a reading only, the geometric limit (last value + second step x
rho/(1 - rho), if rho < 1); the checks of each file (norm, A, B, C, D as PT1's row reports them); whether the rows
that U_L must not change (variant 'nuclear' of 3P^o, both variants of 1P^o (Q_C), the plain rows, T(N, N)) are the
same in both variants; and each step with U_L over the same step without. No published number is used or compared
here.
"""

import hashlib
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
OMEGAS = (6, 8, 10)
ORDER = 8
WITH = "ul_trials_po/ul_po_O{o}_n{n}.json"
WITHOUT = "pt1_rows/pt1_O{o}_n{n}.json"
KNOWN = {"pt1_rows/pt1_O6_n8.json": "55847298bf042d714e2b774fac3db7dade304387ab3a343af30f2a06f3beeea2",
         "pt1_rows/pt1_O8_n8.json": "795c6ff5889f73f5c4de996fe8feb854e96251bfc32c1e9efd04d62040b30a4e",
         "pt1_rows/pt1_O10_n8.json": "2ca3572f95f87af9247ba4cf31f82a625de03b2630f25704d8dbeef4639e342f"}
UNITS = {"T(N,N)": (0, 0), "T(N,E)": (0, 1), "T(E,E)": (1, 1)}
PT10 = {"value": -0.015992641179, "u": 6.29e-05, "D12": -3.117e-05}   # pt10_value_output.txt, variant 'full', 3P^o


def read(rel):
    raw = (HERE / rel).read_bytes()
    if rel in KNOWN and hashlib.sha256(raw).hexdigest() != KNOWN[rel]:
        raise SystemExit(f"{rel} is not rule PT1's committed row (SHA-256)")
    return json.loads(raw)


def series(rows, get):
    v = [get(rows[o]) for o in OMEGAS]
    s1, s2 = v[1] - v[0], v[2] - v[1]
    rho = abs(s2 / s1) if s1 else None
    lim = v[2] + s2 * rho / (1 - rho) if rho is not None and rho < 1 else None
    return {"values": v, "step1": s1, "step2": s2, "rho": rho, "geometric_limit": lim}


def one_variant(rows):
    rec = {"series": {}, "checks": {}}
    for name, (i, j) in UNITS.items():
        rec["series"][f"{name} transformed"] = series(rows, lambda r, i=i, j=j: r["forms"]["full"]["3Po"]["T"][i][j])
    rec["series"]["T(E,E) plain"] = series(rows, lambda r: r["forms"]["full"]["3Po"]["T_plain"][1][1])
    rec["series"]["3Po row transformed"] = series(rows, lambda r: r["rows"]["full"]["3Po"]["row"])
    rec["series"]["3Po row plain"] = series(rows, lambda r: r["rows"]["full"]["3Po"]["row_plain"])
    for o in OMEGAS:
        r = rows[o]
        f = r["forms"]["full"]["3Po"]
        rec["checks"][str(o)] = {"norm_ratio_minus_1": r["norm_ratio"] - 1,
                                 "checkA_rel": r["checkA_dev"] / r["checkA_scale"],
                                 "checkB_rel": f["checkB_dev"] / f["checkB_scale"], "checkC_rel": f["checkC_rel"],
                                 "checkD_sg_dev": f["checkD_sg_dev"], "checkD_sg_kin_dev": f["checkD_sg_kin_dev"],
                                 "checkD_T_rel": f["checkD_T_rel"], "seconds": r["seconds"]}
    return rec


def unchanged_pairs(ul, pl):
    """The numbers U_L must not change: (label, with, without)."""
    out = []
    for o in OMEGAS:
        for var in ("full", "nuclear"):
            for k in ("row", "row_plain"):
                out.append((f"{o} {var} 1Po {k}", ul[o]["rows"][var]["1Po"][k], pl[o]["rows"][var]["1Po"][k]))
        for k in ("row", "row_plain"):
            out.append((f"{o} nuclear 3Po {k}", ul[o]["rows"]["nuclear"]["3Po"][k], pl[o]["rows"]["nuclear"]["3Po"][k]))
        out.append((f"{o} full 3Po row_plain", ul[o]["rows"]["full"]["3Po"]["row_plain"],
                    pl[o]["rows"]["full"]["3Po"]["row_plain"]))
        out.append((f"{o} full 3Po T(N,N)", ul[o]["forms"]["full"]["3Po"]["T"][0][0],
                    pl[o]["forms"]["full"]["3Po"]["T"][0][0]))
    return out


def main():
    ul = {o: read(WITH.format(o=o, n=ORDER)) for o in OMEGAS}
    pl = {o: read(WITHOUT.format(o=o, n=ORDER)) for o in OMEGAS}
    assert all(ul[o]["variant"]["coef"] == 1.0 / 12.0 and ul[o]["variant"]["U_L"] for o in OMEGAS)
    assert all("pt_transformed_p.row" in ul[o]["variant"]["tool"] for o in OMEGAS)
    for rows in (ul, pl):
        assert all((rows[o]["omega"], rows[o]["quadrature_n"]) == (o, ORDER) for o in OMEGAS)
        assert all((rows[o]["chunk"], rows[o]["noise_eps"], rows[o]["check_b"]) == (1500, 1e-13, True) for o in OMEGAS)
    rec = {"omega": list(OMEGAS), "order": ORDER, "with_U_L_files": [WITH.format(o=o, n=ORDER) for o in OMEGAS],
           "without_U_L_files": [WITHOUT.format(o=o, n=ORDER) for o in OMEGAS],
           "with": one_variant(ul), "without": one_variant(pl)}
    pairs = unchanged_pairs(ul, pl)
    rec["unchanged_bit_for_bit"] = all(a == b for _, a, b in pairs)
    rec["unchanged_count"] = len(pairs)
    rec["unchanged_max_rel_diff"] = max(abs(a - b) / abs(b) for _, a, b in pairs)
    ratio = {}
    for name in ("T(E,E) transformed", "3Po row transformed"):
        a, b = rec["with"]["series"][name], rec["without"]["series"][name]
        ratio[name] = [a["step1"] / b["step1"], a["step2"] / b["step2"]]
    rec["step_with_over_without"] = ratio
    last = {vr: rec[vr]["series"]["3Po row transformed"]["values"][-1] for vr in ("with", "without")}
    rec["row_at_10_with_minus_without"] = last["with"] - last["without"]
    rec["PT10_in_use"] = PT10
    f2 = ratio["3Po row transformed"][1]
    rec["reading_PT10_basis_term_if_steps_scale"] = {"factor": f2, "basis_term_without": 2 * abs(PT10["D12"]),
                                                     "basis_term_with": 2 * abs(PT10["D12"]) * f2}
    lines = ["U_L trial (ul_trial_p.py trial-po): the 3P^o (Q_B) row of 2^3P (PT1's row, variant 'full') and its unit",
             "forms in the state basis Omega, with U_L (coef 1/12, D13's) and without (PT1's u). Estimates; scratch",
             "trials, no rule.", "",
             f"State Omega = {', '.join(map(str, OMEGAS))}, order {ORDER}; with U_L: made in this run "
             f"(ul_trials_po/); without U_L: rule PT1's committed rows (pt1_rows/, pinned by SHA-256)"]
    for vr in ("with", "without"):
        lines.append(f"  {vr} U_L:")
        for name, s in rec[vr]["series"].items():
            vals = ", ".join(f"{x:+.9e}" for x in s["values"])
            rho = "none" if s["rho"] is None else f"{s['rho']:.3f}"
            lim = "none" if s["geometric_limit"] is None else f"{s['geometric_limit']:+.6e}"
            lines.append(f"    {name:<22} {vals}; steps {s['step1']:+.3e}, {s['step2']:+.3e}, rho {rho}; "
                         f"geometric limit {lim}")
        for o, c in rec[vr]["checks"].items():
            lines.append(f"    checks at Omega = {o}: norm - 1 {c['norm_ratio_minus_1']:+.1e}, A {c['checkA_rel']:.1e}, "
                         f"B {c['checkB_rel']:.1e}, C {c['checkC_rel']:.1e}, D s_g {c['checkD_sg_dev']:.1e} "
                         f"(kinetic {c['checkD_sg_kin_dev']:.1e}), D T {c['checkD_T_rel']:.1e}; {c['seconds']} s")
    lines.append(f"  The {rec['unchanged_count']} numbers U_L must not change (3P^o 'nuclear', 1P^o both variants, the "
                 f"plain rows, T(N,N)) are the same in both variants, bit for bit: {rec['unchanged_bit_for_bit']}; "
                 f"largest relative difference {rec['unchanged_max_rel_diff']:.1e}")
    for name, (r1, r2) in ratio.items():
        lines.append(f"  {name}: each step with U_L over the same step without: {r1:.3f}, {r2:.3f}")
    lines.append(f"  3P^o row at Omega = 10, with U_L minus without: {rec['row_at_10_with_minus_without']:+.3e}")
    rd = rec["reading_PT10_basis_term_if_steps_scale"]
    lines.append(f"  A reading only: PT10's row in use ({PT10['value']:+.12f}, u {PT10['u']:.2e}) has basis term "
                 f"2|D12| = {rd['basis_term_without']:.3e}; if U_L scaled that step as it scales the step 8 -> 10 "
                 f"({rd['factor']:.3f}), it would be {rd['basis_term_with']:.3e} (not computed)")
    lines.append("Every number here is an estimate from scratch trials. No printed value is used or compared here.")
    text = "\n".join(lines) + "\n"
    (HERE / "ul_trial_po_summary.json").write_text(json.dumps(rec, indent=1) + "\n")
    (HERE / "ul_trial_po_summary_output.txt").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
