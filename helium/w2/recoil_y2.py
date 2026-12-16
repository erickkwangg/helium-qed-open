#!/usr/bin/env python3
"""Task R3 (W2), run 14: y once more, in a family with r12 on the rungs, under a new rule.

    python helium/w2/recoil_y2.py --list                    # the new runs and their commands
    python helium/w2/recoil_y2.py --run-all --pool 4        # runs what is not yet stored
    python helium/w2/recoil_y2.py --assemble                # the rule -> e5_recoil_run14_23S.json, .txt

y = d ln k0/d kappa at kappa = 0 under H + kappa p1.p2 (definition, method and the exact matrices:
recoil_y.py and NOTES.md 19). Run 13's rule gave y = 0.0047874 with u = 3.8e-4, and two thirds of
that u was one step: one power of r12 on the FOUR lowest rungs (family c14) moved y by +1.28e-4.
A diagnostic pair outside that rule, with r12 on the SIX lowest rungs, moved it by -1.7e-7 only
(NOTES.md 19c). This script asks the question properly: a family that has r12 on the rungs from
the start, its own steps in every direction, and a rule fixed before any of the new runs.
Everything is an ESTIMATE; preregistered work; not blind.

RULE OF RUN 14, fixed before any of its runs (2026-12-16). Seen by the agent before this push:
everything of run 13, that is every run of recoil_y.py (r14, r18, r22, c14, x14, s14, k14, t22),
the diagnostic pair (here: c32; y = 0.0047880137, sum rule's derivative 0.03 % below Z dQ1 of its
own S basis), K19's printed a_1 = 0.004785558 and PYP21's -0.800 MHz. None of the new runs exists.

Families. All: 14 rungs, ratio 2, common ladder from 1/2, product rungs a <= 4, b <= 3,
Omega_sec 3, 320 bits, solver lanczos, kappa = +-1/100; Omega_bulk = 4 and Omega_S = 8 unless said.
  c32   : one power of r12 (c <= 1) on the rungs with alpha < 32, six rungs; 870 P functions.
          STORED by run 13 (recoil_y_runs/diagnostic_c32_*.json) and seen; not run again.
  c128  : c <= 1 on the rungs with alpha < 128, eight rungs; 950 functions.           NEW, required
  c32x  : c32 with Omega_bulk = 5; 912 functions.                                      NEW, required
  c32s  : c32 with Omega_S = 10 (411 S functions).                                     NEW, required
  q32   : c <= 2 on the rungs with alpha < 32; 1110 functions.                         NEW, OPTIONAL
From run 13, stored and seen: r14, r22 (no r12 on the rungs; 14 and 22 rungs), k14 (kappa =
2/100), t22 (the scaling test at 22 rungs).

Value: y of c128.
u = 2 |y(c128) - y(c32)|                  the cut for r12 on the rungs
  + 2 |y(c32x) - y(c32)|                  the bulk sets
  + 2 |y(c32s) - y(c32)|                  the S state
  + 2 |y(q32) - y(c32)|                   a second power of r12 on the rungs; ONLY if both runs of
                                          q32 are stored when the rule is applied. If they are
                                          not, this direction is NOT in u, and the output says so.
  + 2 |y(r22) - y(r14)|                   the ladder: the value is taken at 14 rungs, so twice the
                                          WHOLE change from 14 to 22 rungs, measured in run 13's
                                          family without r12 on the rungs (1.7e-6; not run again
                                          in the new family: 22 rungs there are 1190 functions)
  + |y(k14) - y(r14)|                     the step in kappa, of run 13 (1.2e-6)
  + the error of run 13's scaling test t22, in full (8.0e-5), as in run 13's rule. It is measured
    in the family without r12 on the rungs; the same test in the new family at 22 rungs does not
    fit this run. I expect this term to be the largest; it is a proxy and probably too large for y
    (scaling moves every energy, p1.p2 does not), but run 13's rule took it in full and so does
    this one.
NO VALUE if any of these fails:
  - a required run is missing when the rule is applied (c128, c32x, c32s, both signs; and the
    stored c32, r14, r22, k14, t22). The rule is applied to the runs stored at 10:30 UTC;
  - the sum rule's derivative of c128, [D(+kappa) - D(-kappa)]/(2 kappa), differs by more than
    0.15 % from Z times the mass-polarization part of Q1' of the run's OWN S basis (the row of
    recoil_rows with the same number of S functions: 2 (Q1_d1 + 3 Q1) = 0.0545478 at Omega_S = 8).
    Sharper than run 13's guard (1 % against the Omega = 12 state): the families without r12 on
    the rungs are 0.30 to 0.33 % high by this measure, c14 is 0.49 % high and c32 is 0.03 % low,
    so 0.15 % separates the family that misled run 13 from the one that did not. The threshold
    is chosen knowing those numbers;
  - a solver check of a run of c128 above 1e-30 (trace_rel, trace2_rel, trapezoid_rel).
Reported, not guards: the sum rule's derivative of every other family against its own S basis.

Which y is the project's. The value of this rule replaces run 13's (y = 0.004787352, u 3.76e-4)
as the project's y and m alpha^5 recoil row ONLY IF its u is smaller than run 13's. Otherwise
run 13's row stays, and this one is listed beside it as a cross-check. Either way both stay in
the table (compare_w2.py: the project's row first, the other as a cross-check row), and the
older one is not removed. The row: E^(5,1), helium minus He+(1s), = c0 + c1 y with c0, c1 and
u(c0) of recoil_e5.py; u = u(c0) + |c1| u(y). To be compared in this run, after our numbers are
pushed: the row against PYP21 Table 6 (-0.800 MHz). y itself is not compared with K19's a_1 as
a row: that number has no checked target record (NOTES.md 18g).
"""

import argparse
import json
import pathlib
import subprocess
import sys
import time

import mpmath

mpmath.mp.dps = 40
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import recoil_y as run13  # noqa: E402

RUN_DIR = run13.RUN_DIR
Z = 2
OUT = "e5_recoil_run14_23S.json"
RUN13_OUT = "e5_recoil_23S.json"

BASE = {"steps": 14, "omega_bulk": 4, "omega_s": 8}
# name -> what differs from BASE; the order is the order of the queue (q32 early: it is the longest)
NEW = {
    "c128": {"cmax_low": 1, "low_below": "128"},
    "q32": {"cmax_low": 2, "low_below": "32"},
    "c32x": {"cmax_low": 1, "low_below": "32", "omega_bulk": 5},
    "c32s": {"cmax_low": 1, "low_below": "32", "omega_s": 10},
}
C32 = {"cmax_low": 1, "low_below": "32"}     # run 13's diagnostic pair
REQUIRED_NEW = ("c128", "c32x", "c32s")
OPTIONAL_NEW = ("q32",)
FROM_RUN13 = ("r14", "r22", "k14", "t22")    # by recoil_y.pair
STEMS = {"c32": "diagnostic_c32", "c128": "run14_c128", "c32x": "run14_c32x", "c32s": "run14_c32s",
         "q32": "run14_q32"}
SUM_RULE_GUARD = mpmath.mpf("0.0015")
SOLVER_GUARD = 1e-30


def options(name):
    out = dict(BASE)
    out.update(C32 if name == "c32" else NEW[name])
    return out


def command(name, tag):
    opts = options(name)
    return [sys.executable, str(HERE / "run_bethe_log.py"), "--case", "helium", "--steps", str(opts["steps"]),
            "--ratio", "2", "--omega-sec", "3", "--omega-bulk", str(opts["omega_bulk"]), "--omega-s",
            str(opts["omega_s"]), "--prec", "320", "--solver", "lanczos", "--product-from", "0", "--amax", "4",
            "--bmax", "3", "--cmax", "0", "--common-ladder", "1/2", "--cmax-low", str(opts["cmax_low"]),
            "--low-below", opts["low_below"], f"--mass-polarization={'1/100' if tag == 'p' else '-1/100'}",
            "--out", str(RUN_DIR / f"{STEMS[name]}_{tag}.json")]


def run_all(pool, names):
    queue = [(n, tag) for n in names for tag in ("p", "m") if not (RUN_DIR / f"{STEMS[n]}_{tag}.json").exists()]
    running = []
    while queue or running:
        running = [(p, job) for p, job in running if p.poll() is None]
        while queue and len(running) < pool:
            job = queue.pop(0)
            log = open(RUN_DIR / f"{STEMS[job[0]]}_{job[1]}.log", "w")
            running.append((subprocess.Popen(command(*job), stdout=log, stderr=subprocess.STDOUT), job))
            print(time.strftime("%H:%M:%S", time.gmtime()), "started", job, flush=True)
        time.sleep(2)
    print(time.strftime("%H:%M:%S", time.gmtime()), "all done", flush=True)


def pair(name):
    """The two stored runs of a family of this script (or c32), or None; with central differences."""
    runs = {}
    for tag in ("p", "m"):
        path = RUN_DIR / f"{STEMS[name]}_{tag}.json"
        if not path.exists():
            return None
        runs[tag] = json.loads(path.read_text())
    xp, xm = (run13._frac(runs[t]["mass_polarization"]) for t in ("p", "m"))
    if xp + xm != 0 or xp <= 0:
        raise ValueError(f"{name}: the two runs are not symmetric")
    if runs["p"]["n_p"] != runs["m"]["n_p"] or runs["p"]["n_s"] != runs["m"]["n_s"]:
        raise ValueError(f"{name}: the two runs use different bases")
    opts = options(name)
    for tag in runs:                                   # the stored runs are the family the rule names
        r = runs[tag]
        stored = (r["steps"], r["ratio"], r["omega_sec"], r["omega_bulk"], r["omega_s"], r["prec"], r["solver"],
                  r["product_from"], r["amax"], r["bmax"], r["cmax"], r["common_ladder"], r["cmax_low"],
                  r["low_below"])
        named = (opts["steps"], 2, 3, opts["omega_bulk"], opts["omega_s"], 320, "lanczos", 0, 4, 3, 0, "1/2",
                 opts["cmax_low"], opts["low_below"])
        if stored != named:
            raise ValueError(f"{name}_{tag}: the stored run is not the family of the rule: {stored}")

    def derivative(quantity):
        return (mpmath.mpf(runs["p"][quantity]) - mpmath.mpf(runs["m"][quantity])) / (2 * xp)

    return {"name": name, "perturbation": "mass_polarization", "step": mpmath.nstr(xp, 6), "n_p": runs["p"]["n_p"],
            "n_s": runs["p"]["n_s"], "lnk0": {t: runs[t]["lnk0"] for t in runs},
            "D": {t: runs[t]["D"] for t in runs}, "E0": {t: runs[t]["E0"] for t in runs},
            "seconds": {t: runs[t]["seconds_total"] for t in runs},
            "solver_checks_max": max(abs(runs[t]["checks"][c]) for t in runs
                                     for c in ("trace_rel", "trace2_rel", "trapezoid_rel")),
            "d_lnk0": mpmath.nstr(derivative("lnk0"), 15), "d_D": mpmath.nstr(derivative("D"), 12),
            "d_E0": mpmath.nstr(derivative("E0"), 15)}


def own_references():
    """n_s -> Z times the mass-polarization part of Q1' of that S basis (run 12's rows)."""
    out = {}
    for path in sorted((HERE / "recoil_rows").glob("o*.json")):
        row = json.loads(path.read_text())
        out[row["N"]] = Z * (mpmath.mpf(row["Q1_d1"]) + 3 * mpmath.mpf(row["Q1"]))
    return out


def apply_rule(pairs, references, u_run13):
    """pairs: {name: pair or None} for c32, c128, c32x, c32s, q32 and run 13's r14, r22, k14, t22.
    references: n_s -> Z dQ1 of that S basis. Returns (outcome, value fields or None, details)."""
    details = {}
    needed = ("c32",) + REQUIRED_NEW + FROM_RUN13
    missing = [n for n in needed if pairs.get(n) is None]
    if missing:
        return "no value: required runs are missing: " + ", ".join(missing), None, details
    y = {n: mpmath.mpf(pairs[n]["d_lnk0"]) for n in needed if n != "t22"}
    with_q32 = pairs.get("q32") is not None
    if with_q32:
        y["q32"] = mpmath.mpf(pairs["q32"]["d_lnk0"])
    steps = {"cut_32_to_128": y["c128"] - y["c32"], "bulk": y["c32x"] - y["c32"], "s_state": y["c32s"] - y["c32"],
             "ladder_14_to_22_run13": y["r22"] - y["r14"], "kappa_run13": y["k14"] - y["r14"]}
    if with_q32:
        steps["second_power"] = y["q32"] - y["c32"]
    scaling = mpmath.mpf(pairs["t22"]["d_lnk0_error"])
    u = (2 * abs(steps["cut_32_to_128"]) + 2 * abs(steps["bulk"]) + 2 * abs(steps["s_state"])
         + (2 * abs(steps["second_power"]) if with_q32 else 0) + 2 * abs(steps["ladder_14_to_22_run13"])
         + abs(steps["kappa_run13"]) + scaling)
    sum_rule = {}
    for name in ("c32", "c128", "c32x", "c32s") + (("q32",) if with_q32 else ()):
        sum_rule[name] = mpmath.mpf(pairs[name]["d_D"]) / references[pairs[name]["n_s"]] - 1
    details = {"y": {n: mpmath.nstr(v, 12) for n, v in y.items()},
               "steps": {n: mpmath.nstr(v, 6) for n, v in steps.items()},
               "second_power_in_u": with_q32, "scaling_term_t22_run13": mpmath.nstr(scaling, 6),
               "sum_rule_derivative_against_own_S_basis": {n: mpmath.nstr(v, 6) for n, v in sum_rule.items()},
               "solver_checks_max_c128": pairs["c128"]["solver_checks_max"], "u_y_by_the_formula": mpmath.nstr(u, 6),
               "u_y_run13": mpmath.nstr(mpmath.mpf(u_run13), 6)}
    failed = []
    if abs(sum_rule["c128"]) > SUM_RULE_GUARD:
        failed.append("the sum rule's derivative of c128 is off by more than 0.15 %")
    if pairs["c128"]["solver_checks_max"] > SOLVER_GUARD:
        failed.append("a solver check of c128 is above 1e-30")
    if failed:
        return "no value: " + "; ".join(failed), None, details
    replaces = u < mpmath.mpf(u_run13)
    details["project_row"] = "run 14 (this rule)" if replaces else "run 13 (its u is not larger)"
    return "the value of c128", {"y": y["c128"], "u_y": u, "replaces_run13": bool(replaces)}, details


def assemble(out_json, out_txt):
    pairs = {name: pair(name) for name in STEMS}
    pairs.update({name: run13.pair(name) for name in FROM_RUN13})
    recoil = json.loads((HERE / "recoil_e5_23S.json").read_text())
    stored13 = json.loads((HERE / RUN13_OUT).read_text())
    outcome, value, details = apply_rule(pairs, own_references(), stored13["rule_details"]["u_y_by_the_formula"])
    result = {"state": "2^3S", "label": "estimates; rule in the docstring of recoil_y2.py (run 14); not blind",
              "kappa": run13.KAPPA, "rule_outcome": outcome,
              "pairs": {n: p for n, p in pairs.items() if p is not None}, "rule_details": details}
    lines = ["R3 (W2), run 14: y = d ln k0/d kappa under H + kappa p1.p2, helium 2^3S, with r12 on the rungs "
             "(estimates; not blind)", "",
             f"{'family':6s} {'N_P':>5s} {'N_S':>4s} {'step':>8s} {'d ln k0':>18s} {'d D':>16s} {'d E0':>18s}  seconds"]
    for name, p in pairs.items():
        if p is not None:
            lines.append(f"{name:6s} {p['n_p']:5d} {p['n_s']:4d} {p['step']:>8s} {p['d_lnk0']:>18s} {p['d_D']:>16s} "
                         f"{p['d_E0']:>18s}  {p['seconds']['p']}, {p['seconds']['m']}")
    lines += ["", f"rule outcome: {outcome}"] + [f"  {k}: {v}" for k, v in details.items()]
    if value is not None:
        e5 = recoil["e5_recoil"]
        y, u_y = value["y"], value["u_y"]
        rows = {}
        for unit, suffix in (("m alpha^5 (m/M)", ""), ("MHz", "_MHz")):
            c0, c1, u_c0 = (mpmath.mpf(e5[k + suffix]) for k in ("c0", "c1", "u_c0"))
            rows[unit] = (c0 + c1 * y, u_c0 + abs(c1) * u_y, c1 * y)
        result["values"] = {"y": mpmath.nstr(y, 12), "E51": mpmath.nstr(rows["m alpha^5 (m/M)"][0], 12),
                            "E51_MHz": mpmath.nstr(rows["MHz"][0], 12), "c1_y_MHz": mpmath.nstr(rows["MHz"][2], 10)}
        result["u"] = {"y": mpmath.nstr(u_y, 3), "E51": mpmath.nstr(rows["m alpha^5 (m/M)"][1], 3),
                       "E51_MHz": mpmath.nstr(rows["MHz"][1], 3)}
        result["replaces_run13"] = value["replaces_run13"]
        result["inputs"] = {k: e5[k] for k in ("c0", "c1", "u_c0", "c0_MHz", "c1_MHz", "u_c0_MHz")}
        lines += ["", f"y = {result['values']['y']}  (u {result['u']['y']})",
                  f"E^(5,1), helium minus He+(1s) = c0 + c1 y = {result['values']['E51_MHz']} MHz  "
                  f"(u {result['u']['E51_MHz']}); c1 y = {result['values']['c1_y_MHz']} MHz",
                  f"the project's row: {details['project_row']}"]
    pathlib.Path(out_json).write_text(json.dumps(result, indent=1) + "\n")
    pathlib.Path(out_txt).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return result


def e5_recoil_source():
    """The file that holds the project's m alpha^5 recoil row: this rule's, if it gave a value with
    a smaller u than run 13's; otherwise run 13's (the criterion of the docstring)."""
    path = HERE / OUT
    if path.exists():
        data = json.loads(path.read_text())
        if "values" in data and data.get("replaces_run13"):
            return OUT
    return RUN13_OUT


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--run-all", action="store_true")
    ap.add_argument("--pool", type=int, default=4)
    ap.add_argument("--names", nargs="+", default=list(NEW))
    ap.add_argument("--assemble", action="store_true")
    ap.add_argument("--out", default=str(HERE / OUT))
    args = ap.parse_args()
    if args.list:
        for name in args.names:
            for tag in ("p", "m"):
                print(name, tag, " ".join(command(name, tag)[1:]))
    if args.run_all:
        run_all(args.pool, args.names)
    if args.assemble:
        assemble(args.out, str(pathlib.Path(args.out).with_suffix(".txt")))


if __name__ == "__main__":
    main()
