#!/usr/bin/env python3
"""Task R3 (W2), run 4: the convergence steps of the basis family of NOTES.md 9h, at 14 rungs
(estimates; convergence data, NOT a result; no helium value is produced here).

    python helium/w2/family_steps.py            # prints and writes family_steps_output.txt

The family (NOTES.md 9h): common ladder from 1/2, ratio 2, five powers per rung; spectator
exponents 4/5, 5/2, 4; spectator powers b <= B; r12 powers c <= C on the rungs with exponent below
64; the sets (5/2, 4/5), (4/5, 5/2), (4, 4) with Omega_x; bulk sets with Omega_bulk = 4; S state at
Omega_S. Reference point: B = 3, C = 0, Omega_x = 7, Omega_S = 8 (run name sp3_img7).

For each direction the script lists ln k0(K) of response.top_replaced for the two rows of a step, at
the same K, and their difference; and the checks that 9h demands of every row used:
  - J_b(k) grows against the next smaller basis at every grid point (nested P bases, same S state;
    from the files written by `response.py compare`);
  - sum w = P2_b lies below the exact <P^2> of the same S state (p2_exact_23S.json);
  - the solver's trace checks are better than 1e-30.
Run 5 added the two steps "B at Omega_S = 12" (rows in family_top_run5_23S.json).
Inputs (all committed): family_top_23S.json (run 4's rows of `response.py top`),
top_replaced_23S.json (run 3's rows), family_response_*.json, closure_runs.json, p2_exact_23S.json.
The tridiagonal matrices behind them are not committed; each row is reproduced by the command
stored with it in closure_runs.json (run_bethe_log.py --dump-tridiagonal, then response.py).
"""
import json
import pathlib

import mpmath

HERE = pathlib.Path(__file__).resolve().parent
CUTS = ("1.0e+4", "1.0e+5", "1.0e+6")
RULE_K = "1.0e+5"
# (direction, what changes, smaller row, larger row, file of `response.py compare` or None)
STEPS = (
    ("Omega_x", "sets (5/2,4/5), (4/5,5/2), (4,4): Omega_x 6 -> 7 (run 3)", "sp3_img6", "sp3_img7", None),
    ("Omega_x", "Omega_x 7 -> 8", "sp3_img7", "sp3_img8", "family_response_X.json"),
    ("B", "spectator powers on the rungs: b <= 3 -> b <= 4", "sp3_img7", "sp3_img7_b4", "family_response_B.json"),
    ("C", "r12 on the rungs with exponent below 64: c = 0 -> c <= 1", "sp3_img7", "sp3_img7_c1",
     "family_response_C.json"),
    ("Omega_S", "S state: Omega_S 8 -> 12", "sp3_img7", "sp3_img7_s12", None),
    ("Omega_S", "S state: Omega_S 12 -> 14", "sp3_img7_s12", "sp3_img7_s14", None),
    ("Omega_x at Omega_S = 12", "Omega_x 7 -> 8 with the larger S state (are the two directions coupled?)",
     "sp3_img7_s12", "sp3_img8_s12", "family_response_X12.json"),
    # run 5: the B direction with the larger S state, and the test of the prediction of NOTES.md 10d
    ("B at Omega_S = 12", "spectator powers b <= 3 -> b <= 4 with the larger S state", "sp3_img7_s12",
     "sp3_img7_b4_s12", None),
    ("B at Omega_S = 12", "spectator powers b <= 4 -> b <= 5 with the larger S state (10d predicts about 1e-8)",
     "sp3_img7_b4_s12", "sp3_img7_b5_s12", "family_response_B5.json"),
)
# how each run name maps to a row of closure_runs.json (parameters that differ from the reference)
RUN_KEYS = {
    "sp3_img6": {"extra_sets": "4,4,6;5/2,4/5,6;4/5,5/2,6"},
    "sp3_img7": {},
    "sp3_img8": {"extra_sets": "4,4,8;5/2,4/5,8;4/5,5/2,8"},
    "sp3_img7_b4": {"bmax": 4},
    "sp3_img7_c1": {"cmax_low": 1, "low_below": "64"},
    "sp3_img7_s12": {"omega_s": 12},
    "sp3_img7_s14": {"omega_s": 14},
    "sp3_img8_s12": {"omega_s": 12, "extra_sets": "4,4,8;5/2,4/5,8;4/5,5/2,8"},
    "sp3_img7_b4_s12": {"omega_s": 12, "bmax": 4},
    "sp3_img7_b5_s12": {"omega_s": 12, "bmax": 5},
}
REFERENCE = {"steps": 14, "bmax": 3, "cmax": 0, "omega_bulk": 4, "omega_s": 8, "spectators": "4/5,5/2,4",
             "extra_sets": "4,4,7;5/2,4/5,7;4/5,5/2,7", "cmax_low": None, "low_below": None}


def _values():
    """{(run name, K): ln k0(K)} from this run's table and run 3's; and whether the rows that both
    hold (the re-run of the reference point) are the same strings."""
    old = {(r["name"], r["K"]): r["lnk0_K"] for r in json.loads((HERE / "top_replaced_23S.json").read_text())["rows"]}
    new = {}
    for path in (HERE / "family_top_23S.json", HERE / "family_top_run5_23S.json"):       # run 4, run 5
        if path.exists():
            new.update({(r["name"], r["K"]): r["lnk0_K"] for r in json.loads(path.read_text())["rows"]})
    both = sorted(set(old) & set(new))
    same = [old[key] == new[key] for key in both]
    return {**old, **new}, both, same


def closure_row(name):
    want = {**REFERENCE, **RUN_KEYS[name]}
    rows = [r for r in json.loads((HERE / "closure_runs.json").read_text())["rows"]
            if all(r.get(k) == v for k, v in want.items())]
    return rows[0] if len(rows) == 1 else None


def table():
    """(rows, text). A row: direction, label, names, N_P, the values and steps at each K, checks."""
    mpmath.mp.dps = 30
    values, both, same = _values()
    p2 = {r["omega_s"]: mpmath.mpf(r["P2"]) for r in json.loads((HERE / "p2_exact_23S.json").read_text())["rows"]}
    lines = ["Helium 2^3S, basis family of NOTES.md 9h at 14 rungs: convergence steps of ln k0(K), the estimate",
             "of response.top_replaced (estimates; convergence data, NOT a result). Reference point: B = 3, C = 0,",
             "Omega_x = 7, Omega_S = 8 (N_P = 1250). A step is the difference of two rows at the same K.",
             f"re-run of the reference point against run 3's stored rows: {len(both)} values, "
             f"{'all identical' if both and all(same) else 'NOT all identical' if both else 'none in common'}",
             ""]
    rows = []
    for direction, label, lo, hi, response_file in STEPS:
        if any((name, RULE_K) not in values for name in (lo, hi)):
            lines += [f"{direction}: {label}", "  not run yet", ""]
            continue
        run_lo, run_hi = closure_row(lo), closure_row(hi)
        step = {K: mpmath.mpf(values[(hi, K)]) - mpmath.mpf(values[(lo, K)]) for K in CUTS}
        checks = {}
        for name, run in ((lo, run_lo), (hi, run_hi)):
            checks[name] = {"p2_deficit": p2[run["omega_s"]] - mpmath.mpf(run["P2"]),
                            "trace": max(abs(run["checks"]["trace_rel"]), abs(run["checks"]["trace2_rel"]))}
        grows = None
        if response_file and (HERE / response_file).exists():
            resp = json.loads((HERE / response_file).read_text())["rows"]
            assert [r["name"] for r in resp] == [lo, hi] and resp[0]["k"] == resp[1]["k"]
            rel = [(mpmath.mpf(b) - mpmath.mpf(a)) / mpmath.mpf(b) for a, b in zip(resp[0]["J"], resp[1]["J"])]
            grows = (min(rel), len(rel))
        rows.append({"direction": direction, "label": label, "from": lo, "to": hi, "n_p": (run_lo["n_p"], run_hi["n_p"]),
                     "step": step, "checks": checks, "J_min_rel_growth": grows})
        lines.append(f"{direction}: {label}   ({lo} -> {hi}, N_P {run_lo['n_p']} -> {run_hi['n_p']})")
        lines.append("  K        ln k0(K) smaller   ln k0(K) larger    step")
        for K in CUTS:
            lines.append(f"  {K:8s} {values[(lo, K)]:18s} {values[(hi, K)]:18s} {mpmath.nstr(step[K], 4)}")
        for name in (lo, hi):
            c = checks[name]
            lines.append(f"  {name}: <P^2> - sum w = {mpmath.nstr(c['p2_deficit'], 4)} (must be > 0); "
                         f"worst trace check {c['trace']:.1e} (must be < 1e-30)")
        if grows is not None:
            lines.append(f"  J grows at every one of the {grows[1]} grid points: {grows[0] > 0} "
                         f"(smallest relative growth {mpmath.nstr(grows[0], 3)})")
        elif direction == "Omega_S":
            lines.append("  J is not compared: the S state changes, so the two bases are not nested problems")
        else:
            lines.append("  J was not compared for this pair (run 3 stored J for the bulk direction only; the smaller row's")
            lines.append("  tridiagonal matrix was not kept)")
        lines.append("")
    rule = ("B", "C", "Omega_x", "Omega_S")
    done = {r["direction"] for r in rows}
    lines.append("Directions of the rule of 9h with at least one step at 14 rungs: "
                 + ", ".join(d for d in rule if d in done))
    missing = [d for d in rule if d not in done]
    lines.append("Not run yet: " + (", ".join(missing) if missing else "none") + "; and the 18- and 22-rung runs.")
    lines.append("No value follows from this table: the rule takes the largest basis with 22 rungs at K = 1e9.")
    return rows, "\n".join(lines) + "\n"


def main():
    _, text = table()
    print(text, end="")
    (HERE / "family_steps_output.txt").write_text(text)


if __name__ == "__main__":
    main()
