#!/usr/bin/env python3
"""Task W5, run 89: the steps of the 3D^o (Q_B) row of 2^3P and of its unit forms in Omega_D, with stage D13's log
term U_L in u_E and without it (PT1's u), from the scratch trials of ul_trial_p.py (estimates; a reading of trials,
not a rule and not a row in use).

    python helium/w5/ul_trial_summary.py    # writes ul_trial_summary.json and ul_trial_summary_output.txt

Three sets of trials, each at three Omega_D:
  A. state Omega = 4, quadrature order 6, Omega_D = 3, 4, 5: both variants made in this run (ul_trials/ul_*.json,
     ul_trials/plain_*.json, the second with coef 0, which is PT1's u);
  B. state Omega = 6, order 8, Omega_D = 4, 5, 6 (run 87's sizes): with U_L made in this run (ul_trials/ul_O6_*),
     without U_L run 87's committed trials (do_trials/, the same tool and settings; pinned here by SHA-256);
  C. state Omega = 10, order 8, Omega_D = 4, 5, 6 (rule PD1's sizes): with U_L made in this run
     (ul_trials/ul_O10_*), without U_L rule PD1's committed production rows (pd1_rows/, the same tool and settings;
     pinned here by SHA-256).
For each set and variant, and for each of T(N, N), T(N, E), T(E, E) (transformed), the plain T(E, E), the row and
the plain row: the values, the two steps, their ratio rho = |second/first| and, as a reading only, the geometric
limit (last value + second step x rho/(1 - rho), if rho < 1); the checks of each trial file (norm,
A, B, C, D as run 87's tool reports them); whether the 1D^o (Q_C) rows and the plain 3D^o rows are the same in
both variants (U_L changes only family B's u_E); whether set A's trial without U_L at Omega_D = 3 repeats run 87's
committed trial do_trials/do_O4_D3_n6.json; and each step of T(E, E) and of the row with U_L over the same step
without. No published number is used or compared here.
"""

import hashlib
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
SETS = {"A": {"omega": 4, "order": 6, "ds": (3, 4, 5), "plain": "ul_trials/plain_O{o}_D{d}_n{n}.json"},
        "B": {"omega": 6, "order": 8, "ds": (4, 5, 6), "plain": "do_trials/do_O{o}_D{d}_n{n}.json"},
        "C": {"omega": 10, "order": 8, "ds": (4, 5, 6), "plain": "pd1_rows/pd1_O{o}_D{d}_n{n}.json"}}
KNOWN = {"do_trials/do_O6_D4_n8.json": "ff8c2723b9a1a26917de678eabb72fd7e007d1c8ccede7714147ac99c82d3df9",
         "do_trials/do_O6_D5_n8.json": "25c5abac7ffa7a5a0636dd8bda118c48ca4b882391a7dbbf6b31e3a1e1454b71",
         "do_trials/do_O6_D6_n8.json": "3f94e60c6d0b309d7f850d059a229145f307dd8d4f651b2a1e63d33c12cd30ee",
         "do_trials/do_O4_D3_n6.json": "1d602111c9944c8c5d148fd356d69b1a9723b3be5c96052f8e9fc7b4d13ceec1",
         "pd1_rows/pd1_O10_D4_n8.json": "42c2ccb8859e421f16907a20a4a3a1cb2988f254f95c6652bee140dc6d848cb1",
         "pd1_rows/pd1_O10_D5_n8.json": "d90c67d90e20fc3f6913be0057f20c1026db52e70604427f9ac18479b7e4c28e",
         "pd1_rows/pd1_O10_D6_n8.json": "cc40d14183109f87135fba5eddfc3a04fe69af575cdb6dec6f317b997fd316db"}
UNITS = {"T(N,N)": (0, 0), "T(N,E)": (0, 1), "T(E,E)": (1, 1)}


def read(rel):
    raw = (HERE / rel).read_bytes()
    if rel in KNOWN and hashlib.sha256(raw).hexdigest() != KNOWN[rel]:
        raise SystemExit(f"{rel} is not run 87's committed trial (SHA-256)")
    return json.loads(raw)


def series(rows, ds, get):
    v = [get(rows[d]) for d in ds]
    s1, s2 = v[1] - v[0], v[2] - v[1]
    rho = abs(s2 / s1) if s1 else None
    lim = v[2] + s2 * rho / (1 - rho) if rho is not None and rho < 1 else None
    return {"values": v, "step1": s1, "step2": s2, "rho": rho, "geometric_limit": lim}


def one_variant(rows, ds):
    rec = {"series": {}, "checks": {}}
    for name, (i, j) in UNITS.items():
        rec["series"][f"{name} transformed"] = series(rows, ds, lambda r, i=i, j=j: r["forms"]["3Do"]["T"][i][j])
    rec["series"]["T(E,E) plain"] = series(rows, ds, lambda r: r["forms"]["3Do"]["T_plain"][1][1])
    rec["series"]["3Do row transformed"] = series(rows, ds, lambda r: r["rows"]["3Do"]["row"])
    rec["series"]["3Do row plain"] = series(rows, ds, lambda r: r["rows"]["3Do"]["row_plain"])
    for d in ds:
        r = rows[d]
        f = r["forms"]["3Do"]
        rec["checks"][str(d)] = {"norm_ratio_minus_1": r["norm_ratio"] - 1, "checkA_rel": r["checkA_rel"],
                                 "checkB_rel": f["checkB_dev"] / f["checkB_scale"], "checkC_rel": f["checkC_rel"],
                                 "checkD_sg_dev": f["checkD_sg_dev"], "checkD_T_rel": f["checkD_T_rel"],
                                 "seconds": r["seconds"]}
    return rec


def main():
    out = {"sets": {}}
    lines = ["U_L trial (ul_trial_p.py): the 3D^o (Q_B) row of 2^3P and its unit forms in Omega_D, with U_L (coef 1/12,",
             "D13's) and without (PT1's u). Estimates; scratch trials, no rule.", ""]
    for key, cfg in SETS.items():
        o, n, ds = cfg["omega"], cfg["order"], cfg["ds"]
        ul = {d: read(f"ul_trials/ul_O{o}_D{d}_n{n}.json") for d in ds}
        pl = {d: read(cfg["plain"].format(o=o, d=d, n=n)) for d in ds}
        assert all(ul[d]["variant"]["coef"] == 1.0 / 12.0 for d in ds)
        for rows in (ul, pl):
            assert all((rows[d]["omega"], rows[d]["omega_d"], rows[d]["quadrature_n"]) == (o, d, n) for d in ds)
        rec = {"omega": o, "order": n, "omega_d": list(ds), "without_U_L_files": [cfg["plain"].format(o=o, d=d, n=n)
                                                                                for d in ds],
               "with": one_variant(ul, ds), "without": one_variant(pl, ds)}
        rec["same_1Do_rows"] = all(ul[d]["rows"]["1Do"] == pl[d]["rows"]["1Do"] for d in ds)
        rec["same_plain_3Do_rows"] = all(ul[d]["rows"]["3Do"]["row_plain"] == pl[d]["rows"]["3Do"]["row_plain"]
                                         for d in ds)
        pairs = [(ul[d]["rows"]["1Do"][k], pl[d]["rows"]["1Do"][k]) for d in ds for k in ("row", "row_plain")]
        pairs += [(ul[d]["rows"]["3Do"]["row_plain"], pl[d]["rows"]["3Do"]["row_plain"]) for d in ds]
        rec["max_rel_diff_of_those_rows"] = max(abs(a - b) / abs(b) for a, b in pairs)
        ratio = {}
        for name in ("T(E,E) transformed", "3Do row transformed"):
            a, b = rec["with"]["series"][name], rec["without"]["series"][name]
            ratio[name] = [a["step1"] / b["step1"], a["step2"] / b["step2"]]
        rec["step_with_over_without"] = ratio
        out["sets"][key] = rec
        lines.append(f"Set {key}: state Omega = {o}, order {n}, Omega_D = {', '.join(map(str, ds))}; without U_L: "
                     + {"A": "made in this run (coef 0)", "B": "run 87's committed trials (do_trials/)",
                        "C": "rule PD1's committed rows (pd1_rows/)"}[key])
        for vr in ("with", "without"):
            lines.append(f"  {vr} U_L:")
            for name, s in rec[vr]["series"].items():
                vals = ", ".join(f"{x:+.9e}" for x in s["values"])
                rho = "none" if s["rho"] is None else f"{s['rho']:.3f}"
                lim = "none" if s["geometric_limit"] is None else f"{s['geometric_limit']:+.6e}"
                lines.append(f"    {name:<22} {vals}; steps {s['step1']:+.3e}, {s['step2']:+.3e}, rho {rho}; "
                             f"geometric limit {lim}")
            for d, c in rec[vr]["checks"].items():
                lines.append(f"    checks at Omega_D = {d}: norm - 1 {c['norm_ratio_minus_1']:+.1e}, A {c['checkA_rel']:.1e}, "
                             f"B {c['checkB_rel']:.1e}, C {c['checkC_rel']:.1e}, D s_g {c['checkD_sg_dev']:.1e}, "
                             f"D T {c['checkD_T_rel']:.1e}; {c['seconds']} s")
        lines.append(f"  1D^o (Q_C) rows the same in both variants: {rec['same_1Do_rows']}; 3D^o plain rows the same: "
                     f"{rec['same_plain_3Do_rows']}; largest relative difference of those rows "
                     f"{rec['max_rel_diff_of_those_rows']:.1e}")
        for name, (r1, r2) in ratio.items():
            lines.append(f"  {name}: each step with U_L over the same step without: {r1:.3f}, {r2:.3f}")
        lines.append("")
    ref = read("do_trials/do_O4_D3_n6.json")
    a3 = read("ul_trials/plain_O4_D3_n6.json")
    rep = a3["rows"] == ref["rows"] and a3["forms"] == ref["forms"]
    out["setA_without_at_D3_repeats_run87_trial_bit_for_bit"] = rep
    lines.append(f"Set A without U_L at Omega_D = 3 repeats run 87's do_trials/do_O4_D3_n6.json (rows and forms, bit for "
                 f"bit): {rep}")
    lines.append("Every number here is an estimate from scratch trials. No printed value is used or compared here.")
    text = "\n".join(lines) + "\n"
    (HERE / "ul_trial_summary.json").write_text(json.dumps(out, indent=1) + "\n")
    (HERE / "ul_trial_summary_output.txt").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
