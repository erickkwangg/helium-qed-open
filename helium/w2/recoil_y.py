#!/usr/bin/env python3
"""Task R3 (W2), run 13: y, the mass-polarization part of the Bethe logarithm's mass dependence,
for helium 2^3S, and with it the m alpha^5 recoil row E^(5,1) = c0 + c1 y (recoil_e5.py).

    python helium/w2/recoil_y.py --list                         # the runs and their commands
    python helium/w2/recoil_y.py --run-all --pool 4             # runs what is not yet stored
    python helium/w2/recoil_y.py --assemble                     # the rule -> e5_recoil_23S.json, .txt

Definition. H(kappa) = H + kappa p1.p2, in the S state and in the P space alike
(run_bethe_log.py --mass-polarization; exact matrices of mass_polarization.py). y is d ln k0/d kappa
at kappa = 0; then delta_M ln k0 = -1 + y (NOTES.md 18a; y is K19's a_1). Each y below is the
central difference [ln k0(+kappa) - ln k0(-kappa)]/(2 kappa) of two runs in one basis, with the
plain ratio ln k0 = N/D of that basis. Everything is an ESTIMATE; preregistered work; not blind
(the agent knows K19's printed a_1 = 0.004785558 and PYP21's -0.800 MHz).

RULE, fixed before any of its runs (run 13, 2026-12-16). Seen by the agent before this push: one
test pair at 6 rungs in a tiny family (Omega_S = 4, 184 P functions, kappa = +-1/100), which gave
y = 0.0025 and a sum rule 5 % short; and everything of run 12.

Families (all: ratio 2, common ladder from 1/2, product rungs from rung 0 with a <= 4, b <= 3,
Omega_sec 3, 320 bits, solver lanczos; this is the small test family of run 12's scaling test):
  r14, r18, r22 : 14, 18 and 22 rungs; c = 0 on the rungs, Omega_bulk = 4, Omega_S = 8
  c14           : r14 with r12 on the low rungs (c <= 1 where alpha < 8)
  x14           : r14 with Omega_bulk = 5
  s14           : r14 with Omega_S = 10
  k14           : r14 at kappa = +-2/100
  t22 (optional): r22 without p1.p2, kinetic energy times 1 +- 1/1000 (run 12's scaling test)
kappa = 1/100 everywhere else.

Value: y of r22.
u = 2 |y(r22) - y(r18)|                                    (the ladder; twice the last step)
  + 2 |y(c14) - y(r14)| + 2 |y(x14) - y(r14)| + 2 |y(s14) - y(r14)|   (three other directions)
  + |y(k14) - y(r14)|                                      (the step in kappa; the error of the
                                                            central difference is a third of it)
  + the error of d ln k0/dt in the scaling test (exact value -1) at the longest ladder for which
    that test exists when the rule is applied: t22 if both its runs are stored, otherwise the
    stored 18-rung row "c18" of bethe_scaling_test.json (1.2e-4). Taken in full: scaling moves
    every energy, so it is the harder case for a fixed ladder (NOTES.md 18h).
NO VALUE if any of these fails:
  - a required run is missing (r14, r18, r22, c14, x14, s14, k14; both signs);
  - |y(r22) - y(r18)| > |y(r18) - y(r14)| (the ladder steps must not grow);
  - the sum rule's derivative: [D(+kappa) - D(-kappa)]/(2 kappa) of r22 differs from
    Z dQ1 (Z = 2; dQ1 = the mass-polarization part of Q1', stored by recoil_e5.py from the S state
    alone: 0.0273068) by more than 1 % of it. p1.p2 commutes with P, so the sum rule
    D = 2 pi Z <delta^3(r1) + delta^3(r2)> holds at every kappa, and its derivative in the P basis
    is a sum of two terms of order 1 that cancel to 0.055: a wrong P-space matrix would show;
  - a solver check of a run of r22 above 1e-30 (trace_rel, trace2_rel, trapezoid_rel).
The row: E^(5,1), helium minus He+(1s), = c0 + c1 y, with c0, c1 and u(c0) as stored by
recoil_e5.py; u = u(c0) + |c1| u(y). To be compared in this run, after our numbers are pushed:
this row against PYP21 Table 6 (-0.800 MHz). y itself is NOT compared with K19's a_1 as a row of
the table: that number has no checked target record (NOTES.md 18g).
Deadline: the rule is applied to the runs stored at 09:15 UTC; a missing required run means no
value in this run, and the next run finishes the list.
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
RUN_DIR = HERE / "recoil_y_runs"
KAPPA = "1/100"
Z = 2

BASE = {"steps": 14, "omega_bulk": 4, "omega_s": 8}


def _family(**changes):
    out = dict(BASE)
    out.update(changes)
    return out


# name -> (basis options, perturbation option, its two values); the order is the order of the queue
FAMILIES = {
    "r22": (_family(steps=22), "mass-polarization", ("1/100", "-1/100")),
    "r18": (_family(steps=18), "mass-polarization", ("1/100", "-1/100")),
    "r14": (_family(), "mass-polarization", ("1/100", "-1/100")),
    "c14": (_family(cmax_low=1, low_below="8"), "mass-polarization", ("1/100", "-1/100")),
    "s14": (_family(omega_s=10), "mass-polarization", ("1/100", "-1/100")),
    "x14": (_family(omega_bulk=5), "mass-polarization", ("1/100", "-1/100")),
    "k14": (_family(), "mass-polarization", ("2/100", "-2/100")),
    "t22": (_family(steps=22), "kinetic-scale", ("1001/1000", "999/1000")),
}
REQUIRED = ("r14", "r18", "r22", "c14", "x14", "s14", "k14")
DERIVATIVE_GUARD = mpmath.mpf("0.01")
SOLVER_GUARD = 1e-30


def command(name, tag):
    opts, perturbation, values = FAMILIES[name]
    cmd = [sys.executable, str(HERE / "run_bethe_log.py"), "--case", "helium", "--steps", str(opts["steps"]),
           "--ratio", "2", "--omega-sec", "3", "--omega-bulk", str(opts["omega_bulk"]), "--omega-s",
           str(opts["omega_s"]), "--prec", "320", "--solver", "lanczos", "--product-from", "0", "--amax", "4",
           "--bmax", "3", "--cmax", "0", "--common-ladder", "1/2"]
    if "cmax_low" in opts:
        cmd += ["--cmax-low", str(opts["cmax_low"]), "--low-below", opts["low_below"]]
    cmd += [f"--{perturbation}={values[0 if tag == 'p' else 1]}", "--out", str(RUN_DIR / f"{name}_{tag}.json")]
    return cmd


def run_all(pool, names):
    RUN_DIR.mkdir(exist_ok=True)
    queue = [(n, tag) for n in names for tag in ("p", "m") if not (RUN_DIR / f"{n}_{tag}.json").exists()]
    running = []
    while queue or running:
        running = [(p, job) for p, job in running if p.poll() is None]
        while queue and len(running) < pool:
            job = queue.pop(0)
            log = open(RUN_DIR / f"{job[0]}_{job[1]}.log", "w")
            running.append((subprocess.Popen(command(*job), stdout=log, stderr=subprocess.STDOUT), job))
            print(time.strftime("%H:%M:%S", time.gmtime()), "started", job, flush=True)
        time.sleep(2)
    print(time.strftime("%H:%M:%S", time.gmtime()), "all done", flush=True)


def _frac(text):
    num, _, den = text.partition("/")
    return mpmath.mpf(int(num)) / int(den or 1)


def pair(name):
    """The two stored runs of a family, or None; with the central differences."""
    runs = {}
    for tag in ("p", "m"):
        path = RUN_DIR / f"{name}_{tag}.json"
        if not path.exists():
            return None
        runs[tag] = json.loads(path.read_text())
    key = "mass_polarization" if FAMILIES[name][1] == "mass-polarization" else "kinetic_scale"
    xp, xm = _frac(runs["p"][key]), _frac(runs["m"][key])
    step = (xp - xm) / 2
    centre = (xp + xm) / 2
    if key == "mass_polarization" and centre != 0 or key == "kinetic_scale" and centre != 1:
        raise ValueError(f"{name}: the two runs are not symmetric")
    if runs["p"]["n_p"] != runs["m"]["n_p"] or runs["p"]["n_s"] != runs["m"]["n_s"]:
        raise ValueError(f"{name}: the two runs use different bases")

    def derivative(quantity):
        return (mpmath.mpf(runs["p"][quantity]) - mpmath.mpf(runs["m"][quantity])) / (2 * step)

    out = {"name": name, "perturbation": key, "step": mpmath.nstr(step, 6), "n_p": runs["p"]["n_p"],
           "n_s": runs["p"]["n_s"], "lnk0": {t: runs[t]["lnk0"] for t in runs},
           "D": {t: runs[t]["D"] for t in runs}, "E0": {t: runs[t]["E0"] for t in runs},
           "seconds": {t: runs[t]["seconds_total"] for t in runs},
           "solver_checks_max": max(abs(runs[t]["checks"][c]) for t in runs
                                    for c in ("trace_rel", "trace2_rel", "trapezoid_rel")),
           "d_lnk0": mpmath.nstr(derivative("lnk0"), 15), "d_D": mpmath.nstr(derivative("D"), 12),
           "d_E0": mpmath.nstr(derivative("E0"), 15)}
    if key == "kinetic_scale":
        exact = -(mpmath.log(xp) - mpmath.log(xm)) / (2 * step)
        out["d_lnk0_exact"] = mpmath.nstr(exact, 15)
        out["d_lnk0_error"] = mpmath.nstr(abs(derivative("lnk0") - exact), 6)
    return out


def apply_rule(pairs, dq1_mp, scaling_c18_error):
    """pairs: {name: pair(name) or None}. Returns (outcome, value fields or None, details)."""
    details = {}
    missing = [n for n in REQUIRED if pairs.get(n) is None]
    if missing:
        return "no value: required runs are missing: " + ", ".join(missing), None, details
    y = {n: mpmath.mpf(pairs[n]["d_lnk0"]) for n in REQUIRED}
    steps = {"ladder_18_to_22": y["r22"] - y["r18"], "ladder_14_to_18": y["r18"] - y["r14"],
             "c14": y["c14"] - y["r14"], "x14": y["x14"] - y["r14"], "s14": y["s14"] - y["r14"],
             "k14": y["k14"] - y["r14"]}
    if pairs.get("t22") is not None:
        scaling, scaling_source = mpmath.mpf(pairs["t22"]["d_lnk0_error"]), "t22 (22 rungs, this run)"
    else:
        scaling, scaling_source = mpmath.mpf(scaling_c18_error), "c18 of bethe_scaling_test.json (18 rungs, run 12)"
    expected_dD = Z * mpmath.mpf(dq1_mp)
    dD = mpmath.mpf(pairs["r22"]["d_D"])
    sum_rule = dD / expected_dD - 1
    u = (2 * abs(steps["ladder_18_to_22"]) + 2 * abs(steps["c14"]) + 2 * abs(steps["x14"]) + 2 * abs(steps["s14"])
         + abs(steps["k14"]) + scaling)
    details = {"y": {n: mpmath.nstr(v, 12) for n, v in y.items()},
               "steps": {n: mpmath.nstr(v, 6) for n, v in steps.items()},
               "scaling_term": mpmath.nstr(scaling, 6), "scaling_source": scaling_source,
               "sum_rule_derivative": mpmath.nstr(dD, 12), "sum_rule_expected": mpmath.nstr(expected_dD, 12),
               "sum_rule_relative_difference": mpmath.nstr(sum_rule, 6),
               "solver_checks_max_r22": pairs["r22"]["solver_checks_max"], "u_y_by_the_formula": mpmath.nstr(u, 6)}
    failed = []
    if abs(steps["ladder_18_to_22"]) > abs(steps["ladder_14_to_18"]):
        failed.append("the ladder step grows")
    if abs(sum_rule) > DERIVATIVE_GUARD:
        failed.append("the sum rule's derivative is off by more than 1 %")
    if pairs["r22"]["solver_checks_max"] > SOLVER_GUARD:
        failed.append("a solver check of r22 is above 1e-30")
    if failed:
        return "no value: " + "; ".join(failed), None, details
    return "the value of r22", {"y": y["r22"], "u_y": u}, details


def assemble(out_json, out_txt):
    pairs = {name: pair(name) for name in FAMILIES}
    recoil = json.loads((HERE / "recoil_e5_23S.json").read_text())
    scaling_rows = {r["name"]: r for r in json.loads((HERE / "bethe_scaling_test.json").read_text())["rows"]}
    outcome, value, details = apply_rule(pairs, recoil["values"]["dQ1_mass_polarization"],
                                         scaling_rows["c18"]["lnk0_derivative_error"])
    result = {"state": "2^3S", "label": "estimates; rule in the docstring of recoil_y.py (run 13); not blind",
              "kappa": KAPPA, "rule_outcome": outcome, "pairs": {n: p for n, p in pairs.items() if p is not None},
              "rule_details": details}
    lines = ["R3 (W2), run 13: y = d ln k0/d kappa under H + kappa p1.p2, helium 2^3S (estimates; not blind)",
             "", f"{'family':6s} {'N_P':>5s} {'N_S':>4s} {'step':>8s} {'d ln k0':>18s} {'d D':>16s} {'d E0':>18s}  seconds"]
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
        result["inputs"] = {k: e5[k] for k in ("c0", "c1", "u_c0", "c0_MHz", "c1_MHz", "u_c0_MHz")}
        lines += ["", f"y = {result['values']['y']}  (u {result['u']['y']})",
                  f"E^(5,1), helium minus He+(1s) = c0 + c1 y = {result['values']['E51_MHz']} MHz  "
                  f"(u {result['u']['E51_MHz']}); c1 y = {result['values']['c1_y_MHz']} MHz"]
    pathlib.Path(out_json).write_text(json.dumps(result, indent=1) + "\n")
    pathlib.Path(out_txt).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return result


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--run-all", action="store_true")
    ap.add_argument("--pool", type=int, default=4)
    ap.add_argument("--names", nargs="+", default=list(FAMILIES))
    ap.add_argument("--assemble", action="store_true")
    ap.add_argument("--out", default=str(HERE / "e5_recoil_23S.json"))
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
