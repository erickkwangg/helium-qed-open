#!/usr/bin/env python3
"""Task W5, run 50: rule SQ1, the quadrature-order part of S_HR's u for 2^3S and 2^3P from the order steps of the
same sums at a small basis (estimates).

    python helium/w5/sq1_order.py             # rule SQ1 on the committed rows; writes sq1_value.json and _output.txt
    python helium/w5/sq1_order.py --dry-run   # the same arithmetic, printed, nothing written

The four new rows (production, fixed here, run once each after this file is pushed, committed as produced):

    python helium/w5/pfree_trial.py --omega 2 --n 12 --chunk 1500 --out helium/w5/sq1_rows/p_omega2_n12_chunk1500.json
    python helium/w5/pfree_trial.py --omega 2 --n 14 --chunk 1500 --out helium/w5/sq1_rows/p_omega2_n14_chunk1500.json
    python helium/w5/sh1_shr.py rows --omega 6 --n 12 --chunk 1500 --out helium/w5/sq1_rows/s_omega6_n12_chunk1500.json
    python helium/w5/sh1_shr.py rows --omega 6 --n 14 --chunk 1500 --out helium/w5/sq1_rows/s_omega6_n14_chunk1500.json

Why. The values of S_HR in use are rule SP5's for 2^3P (S12 uses it) and rule SH2's for 2^3S (S9 uses it). Each is
taken at quadrature order 8 (ea_prime.log_rule), and each u has a term "twice the order step", the change from order
8 to order 10 at the largest basis where both orders were run: 1.71e-4 of SP5's u (4.41e-4) and 1.57e-4 of SH2's
(4.88e-4). Through E_SE and E_VP (coefficient 2.0755 in the total) that is 3.5e-4 of 2^3P's total u (2.17e-3) and
3.3e-4 of 2^3S's (1.07e-3).

What the committed rows show (read before this rule was written; NOTES 59):
  - the order-8 -> 10 step of the value's form hardly depends on the basis:
      2^3S (transformed sum): +7.853917e-5 at Omega = 6 (rule SH1's rows, double), +7.853482e-5 at Omega = 10
           (rule SH2's rows, long double);
      2^3P ("both" form): +8.566517e-5 at Omega = 2 (run 47's order-check rows), +8.531354e-5 at Omega = 8 (SP4's rows);
  - in both states the step sits in the explicit quadratures of the state alone (SH1's Q_f, Q_fprime, Q_g; the trial's
    scalars qf, qfp, qg_w): +8.43e-5 and +8.41e-5 of 2^3P's steps at Omega = 2 and 8 are the "scalar" part, and the
    basis sums' part is 1.3e-6 and 1.2e-6 (2^3S: 3.3e-7 at both bases). Those quadratures converge fast with the
    basis, so their quadrature error is nearly the same at every basis;
  - at Omega = 2 the step from order 6 to 8 is +3.36e-3 and from 8 to 10 +8.57e-5 (a factor 39).
So the order part of u is a fixed quadrature error, which the next orders at a small basis measure cheaply.

RULE SQ1 (written and pushed before any of the four rows above existed). For each state, with s(Omega, n) the
value's form (2^3S: SH1's and SH2's `S_HR_transformed`; 2^3P: pfree_trial's `S_HR_free_both`):
  - Inputs, all committed: the value row s_v = s(Omega_v, 8) and the other u parts of the value's rule (SP5:
    Omega = 10; SH2: Omega = 12, chunk 250); the order-8 -> 10 step at the large basis, D8 = s(Omega_a, 10) -
    s(Omega_a, 8) (SP4's rows, Omega_a = 8; SH2's rows, Omega_a = 10); and at the small basis Omega_s (2^3P: 2,
    run 47's order-check rows and the two new rows; 2^3S: 6, SH1's rows and the two new rows) the steps
    d8 = s(Omega_s, 10) - s(Omega_s, 8), d10 = s(Omega_s, 12) - s(Omega_s, 10), d12 = s(Omega_s, 14) - s(Omega_s, 12).
  - Value: S = s_v + D8 + d10 + d12 (the value carried to order 14).
  - u, added linearly: the value rule's own u parts except its order step, unchanged (SP5: twice the Omega step, the
    noise term, half the asymmetry; SH2: twice the Omega step, the rounding term, the noise term, half the
    asymmetry), plus the order term
        u_order = 2 |d12| + 2 |D8 - d8| (1 + |d10 + d12| / |d8|):
    twice the last order step, and twice the change of the first step between the two bases, applied also to the
    later steps in proportion (the extrapolation from Omega_a, or Omega_s, to Omega_v).
  - Guards; if one fails, the rule gives no value and writes nothing:
    (1) the value rules' checks all pass (SP5's six, SH2's six), and s_v, D8 and every other u part recomputed here
        from their committed rows equal what those rules stored (SP5 to 1e-12 relative; SH2's stored steps to
        1e-12 relative and its printed value and u to their printed digits);
    (2) each of the four new rows has the state, Omega, order, chunk and rule 'log' named above, and passes its own
        built-in checks at these limits: 2^3P rows |checkC3_rel| <= 1e-6, |checkC3_kin_rel| <= 1e-5, each |checkC4|
        <= 1e-6, |checkD2_dev| <= 1e-9 checkD2_scale, |norm_ratio - 1| <= 1e-8; 2^3S rows |psi_g| <= 1e-6 (SH2's
        check 3), |H_R_prime - H_R_prime_direct| <= 1e-9 |H_R_prime|, |norm_ratio - 1| <= 1e-8;
    (3) the steps fall at the small basis: |d12| < |d10| < |d8|;
    (4) the first step agrees between the two bases: |D8 - d8| <= 0.01 |d8|.
  - Use rule, fixed now and applied by a later rule (S13), not here: for each state, SQ1's S_HR replaces the one the
    current assembly uses (S12: SP5's for 2^3P; S9: SH2's for 2^3S) if and only if its u is smaller; u is widened
    by the difference if the two differ by more than their u's added.
A rule that gives no value is not changed afterwards.

**Not blind.** I knew SP5's and SH2's values and u, D8 and d8 for both states (above), the Omega = 2 order steps 6 ->
8 and 8 -> 10, and the printed S_HR of both states. So the value is known in advance except d10 + d12, and u except
u_order. What the rule fixes before the new rows exist is the arithmetic, the guards and the use rule. No printed value
enters it. Everything here is an **estimate**.
"""

import argparse
import json
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
ROWS_DIR = HERE / "sq1_rows"
VALUE_FILE = HERE / "sq1_value.json"
OUTPUT_FILE = HERE / "sq1_value_output.txt"
RULE = "SQ1"
NEW_ROWS = {
    "2^3P": {(2, 12): "p_omega2_n12_chunk1500.json", (2, 14): "p_omega2_n14_chunk1500.json"},
    "2^3S": {(6, 12): "s_omega6_n12_chunk1500.json", (6, 14): "s_omega6_n14_chunk1500.json"},
}
SMALL_OMEGA = {"2^3P": 2, "2^3S": 6}
CHUNK = 1500
STEP_AGREEMENT = 0.01


def _load(path):
    return json.loads(pathlib.Path(path).read_text())


def _sh_row(path):
    """The single row of an SH1 or SH2 row file."""
    rows = _load(path)["rows"]
    assert len(rows) == 1, path
    return rows[0]


def both_value(row):
    """pfree_trial's "both" form at full double precision (as SP4/SP5 read it); the row's 12-decimal string must agree."""
    v = float(row["forms"]["both"]["value"])
    assert abs(v - float(row["S_HR_free_both"])) <= 1e-11, row.get("omega")
    return v


def _rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def inputs_p(here=HERE):
    """2^3P: SP5's value row and stored u parts, SP4's Omega = 8 rows, run 47's Omega = 2 order-check rows."""
    sp5 = _load(here / "sp5_value.json")
    rows = {}
    for (om, n) in ((10, 8), (8, 8), (8, 10)):
        r = _load(here / "sp4_rows" / f"omega{om}_n{n}_chunk1500.json")
        rows[(om, n)] = both_value(r)
    small = {}
    for n in (8, 10):
        r = _load(here / "pfree_trial_rows" / "order_check" / f"omega2_n{n}_chunk1500.json")
        assert (r["state"], r["omega"], r["quadrature_n"], r["chunk"], r["rule"]) == ("2^3P", 2, n, 1500, "log")
        small[n] = both_value(r)
    errors = []
    if sp5.get("rule") != "SP5" or not all(sp5["checks"].values()):
        errors.append("SP5's checks do not all pass")
    s_v = rows[(10, 8)]
    D8 = rows[(8, 10)] - rows[(8, 8)]
    recomputed = {"value": s_v, "omega_step_x2": 2 * abs(rows[(10, 8)] - rows[(8, 8)]), "order_step_x2": 2 * abs(D8)}
    stored = {"value": sp5["value"], "omega_step_x2": sp5["u_parts"]["omega_step_x2"],
              "order_step_x2": sp5["u_parts"]["order_step_x2"]}
    for k in recomputed:
        if _rel(recomputed[k], stored[k]) > 1e-12:
            errors.append(f"SP5 {k}: recomputed {recomputed[k]!r} against stored {stored[k]!r}")
    if abs(sum(sp5["u_parts"].values()) - sp5["u"]) > 1e-15:
        errors.append("SP5's u is not the sum of its parts")
    kept = {k: v for k, v in sp5["u_parts"].items() if k != "order_step_x2"}
    return {"state": "2^3P", "value_rule": "SP5", "value_row": "(10, 8, 1500)", "omega_v": 10, "omega_a": 8,
            "s_v": s_v, "D8": D8, "small_rows": small, "kept_u_parts": kept, "old_value": sp5["value"],
            "old_u": sp5["u"], "old_order_step_x2": sp5["u_parts"]["order_step_x2"], "errors": errors}


def inputs_s(here=HERE):
    """2^3S: SH2's rows and stored steps, SH1's Omega = 6 rows."""
    sh2 = _load(here / "sh2_value.json")
    r = {k: _sh_row(here / "sh2_rows" / f"omega{k[0]}_n{k[1]}_chunk{k[2]}.json")
         for k in ((12, 8, 250), (12, 8, 150), (10, 8, 250), (10, 10, 250))}
    t = {k: float(v["S_HR_transformed"]) for k, v in r.items()}
    small = {}
    for n in (8, 10):
        row = _sh_row(here / "sh1_rows" / f"omega6_n{n}_chunk1500.json")
        assert (row["omega"], row["quadrature_n"], row["chunk"], row["rule"]) == (6, n, 1500, "log")
        small[n] = float(row["S_HR_transformed"])
    errors = []
    if sh2.get("rule") != "SH2" or not sh2.get("all_checks_pass") or not all(sh2["checks"].values()):
        errors.append("SH2's checks do not all pass")
    if list(sh2["value_row"]) != [12, 8, 250]:
        errors.append("SH2's value row is not (12, 8, 250)")
    s_v = t[(12, 8, 250)]
    D8 = t[(10, 10, 250)] - t[(10, 8, 250)]
    steps = {"omega_10_to_12": t[(12, 8, 250)] - t[(10, 8, 250)], "order_8_to_10_at_omega_10": D8,
             "chunk_250_to_150_at_omega_12": t[(12, 8, 150)] - t[(12, 8, 250)]}
    for k, v in steps.items():
        if _rel(v, sh2["steps"][k]) > 1e-12:
            errors.append(f"SH2 step {k}: recomputed {v!r} against stored {sh2['steps'][k]!r}")
    vrow = r[(12, 8, 250)]
    parts = {"omega_step_x2": 2 * abs(steps["omega_10_to_12"]), "order_step_x2": 2 * abs(D8),
             "rounding": abs(steps["chunk_250_to_150_at_omega_12"]),
             "noise": max(abs(x) for x in vrow["noise_changes"]), "half_asymmetry": 0.5 * abs(float(vrow["asymmetry"]))}
    for k, v in parts.items():
        if f"{v:.2e}" != sh2["u_parts"][k]:
            errors.append(f"SH2 u part {k}: recomputed {v:.2e} against stored {sh2['u_parts'][k]}")
    if f"{sum(parts.values()):.2e}" != sh2["u"] or f"{s_v:.9f}" != sh2["S_HR"]:
        errors.append("SH2's value or u does not match its printed digits")
    kept = {k: v for k, v in parts.items() if k != "order_step_x2"}
    return {"state": "2^3S", "value_rule": "SH2", "value_row": "(12, 8, 250)", "omega_v": 12, "omega_a": 10,
            "s_v": s_v, "D8": D8, "small_rows": small, "kept_u_parts": kept, "old_value": s_v,
            "old_u": sum(parts.values()), "old_order_step_x2": parts["order_step_x2"], "errors": errors}


def new_row_value(state, path, omega, n):
    """The value's form at a new row, with guard (2) applied; returns (value or None, list of failures)."""
    fails = []
    if not pathlib.Path(path).exists():
        return None, [f"{pathlib.Path(path).name}: missing"]
    if state == "2^3P":
        r = _load(path)
        key = (r.get("state"), r.get("omega"), r.get("quadrature_n"), r.get("chunk"), r.get("rule"))
        if key != ("2^3P", omega, n, CHUNK, "log"):
            fails.append(f"{pathlib.Path(path).name}: row is {key}")
        lim = [("checkC3_rel", 1e-6), ("checkC3_kin_rel", 1e-5), ("checkC4_gPq_rel", 1e-6), ("checkC4_gPU_rel", 1e-6),
               ("checkC4_lap_rel", 1e-6)]
        for k, tol in lim:
            if not abs(float(r[k])) <= tol:
                fails.append(f"{pathlib.Path(path).name}: |{k}| = {abs(float(r[k])):.2e} > {tol:g}")
        if not abs(float(r["checkD2_dev"])) <= 1e-9 * float(r["checkD2_scale"]):
            fails.append(f"{pathlib.Path(path).name}: check D2 {r['checkD2_dev']} at scale {r['checkD2_scale']}")
        if not abs(float(r["norm_ratio"]) - 1) <= 1e-8:
            fails.append(f"{pathlib.Path(path).name}: norm ratio {r['norm_ratio']}")
        value = both_value(r)
    else:
        r = _sh_row(path)
        key = (r.get("omega"), r.get("quadrature_n"), r.get("chunk"), r.get("rule"))
        if key != (omega, n, CHUNK, "log"):
            fails.append(f"{pathlib.Path(path).name}: row is {key}")
        if not abs(float(r["psi_g"])) <= 1e-6:
            fails.append(f"{pathlib.Path(path).name}: |<psi|g>| = {abs(float(r['psi_g'])):.2e}")
        hp, hpd = float(r["H_R_prime"]), float(r["H_R_prime_direct"])
        if not abs(hp - hpd) <= 1e-9 * abs(hp):
            fails.append(f"{pathlib.Path(path).name}: H_R' {hp} against {hpd}")
        if not abs(float(r["norm_ratio"]) - 1) <= 1e-8:
            fails.append(f"{pathlib.Path(path).name}: norm ratio {r['norm_ratio']}")
        value = float(r["S_HR_transformed"])
    if not math.isfinite(value):
        fails.append(f"{pathlib.Path(path).name}: value not finite")
    return value, fails


def apply_rule(inp, s12, s14):
    """Rule SQ1's arithmetic for one state, given its inputs and the two new rows' values."""
    s8, s10 = inp["small_rows"][8], inp["small_rows"][10]
    d8, d10, d12 = s10 - s8, s12 - s10, s14 - s12
    D8 = inp["D8"]
    errors = list(inp["errors"])
    if not abs(d12) < abs(d10) < abs(d8):
        errors.append(f"guard 3: the steps do not fall ({d8:+.3e}, {d10:+.3e}, {d12:+.3e})")
    if not abs(D8 - d8) <= STEP_AGREEMENT * abs(d8):
        errors.append(f"guard 4: the first step differs between the bases ({D8:+.6e} against {d8:+.6e})")
    u_order = 2 * abs(d12) + 2 * abs(D8 - d8) * (1 + abs(d10 + d12) / abs(d8))
    parts = dict(inp["kept_u_parts"])
    parts["order_term"] = u_order
    value = inp["s_v"] + D8 + d10 + d12
    return {"state": inp["state"], "value_rule": inp["value_rule"], "value_row": inp["value_row"],
            "s_v": inp["s_v"], "small_omega": SMALL_OMEGA[inp["state"]], "large_omega": inp["omega_a"],
            "steps": {"D8": D8, "d8": d8, "d10": d10, "d12": d12, "D8_minus_d8": D8 - d8},
            "correction": D8 + d10 + d12, "value": value, "u_parts": parts, "u": sum(parts.values()),
            "old": {"rule": inp["value_rule"], "value": inp["old_value"], "u": inp["old_u"],
                    "order_step_x2": inp["old_order_step_x2"]},
            "errors": errors}


def run(rows_dir=ROWS_DIR, here=HERE, override=None):
    """Rule SQ1 for both states. `override` = {state: (s12, s14)} for a dry run (nothing is read from rows_dir)."""
    out = {"rule": RULE, "states": {}, "all_guards_pass": True}
    for state, getter in (("2^3P", inputs_p), ("2^3S", inputs_s)):
        inp = getter(here)
        om = SMALL_OMEGA[state]
        if override is not None:
            s12, s14 = override[state]
            fails = []
        else:
            s12, f12 = new_row_value(state, pathlib.Path(rows_dir) / NEW_ROWS[state][(om, 12)], om, 12)
            s14, f14 = new_row_value(state, pathlib.Path(rows_dir) / NEW_ROWS[state][(om, 14)], om, 14)
            fails = f12 + f14
        if s12 is None or s14 is None:
            res = {"state": state, "errors": list(inp["errors"]) + fails}
        else:
            res = apply_rule(inp, s12, s14)
            res["errors"] = res["errors"] + fails
            res["new_rows"] = {"order_12": s12, "order_14": s14}
        out["states"][state] = res
        if res["errors"]:
            out["all_guards_pass"] = False
    return out


def report(out):
    lines = ["W5 run 50: rule SQ1 (helium/w5/sq1_order.py), the order part of S_HR's u from the order steps at a small",
             "basis; estimates; not blind (docstring); no printed value used; no comparison here", ""]
    for state, r in out["states"].items():
        if "value" not in r:
            lines.append(f"{state}: no value ({'; '.join(r['errors'])})")
            continue
        st = r["steps"]
        lines += [f"{state}: value rule {r['value_rule']} at {r['value_row']}: s_v = {r['s_v']:.12f}",
                  f"  order steps at Omega = {r['small_omega']}: d8 = {st['d8']:+.6e}, d10 = {st['d10']:+.6e},"
                  f" d12 = {st['d12']:+.6e}",
                  f"  order step 8 -> 10 at Omega = {r['large_omega']}: D8 = {st['D8']:+.6e}; D8 - d8 = {st['D8_minus_d8']:+.3e}",
                  f"  correction D8 + d10 + d12 = {r['correction']:+.6e}",
                  f"  S_HR({state}) = {r['value']:.12f}, u = {r['u']:.3e}",
                  "  u parts: " + ", ".join(f"{k} {v:.2e}" for k, v in r["u_parts"].items()),
                  f"  before ({r['old']['rule']}): {r['old']['value']:.12f}, u = {r['old']['u']:.3e}"
                  f" (its order step x2 {r['old']['order_step_x2']:.2e})",
                  f"  guards: {'pass' if not r['errors'] else 'FAIL: ' + '; '.join(r['errors'])}", ""]
    lines.append(f"all guards pass: {out['all_guards_pass']}")
    lines.append("Use rule (fixed in SQ1, applied by a later rule S13, not here): SQ1's S_HR replaces the one in use iff "
                 "its u is smaller; u widened by the difference if the two differ by more than their u's added.")
    return "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--rows", default=str(ROWS_DIR))
    ap.add_argument("--outdir", default=str(HERE))
    ap.add_argument("--dry-run", action="store_true",
                    help="made-up new rows (each small-basis step a tenth of the one before), printed only")
    a = ap.parse_args(argv)
    override = None
    if a.dry_run:
        override = {}
        for state, getter in (("2^3P", inputs_p), ("2^3S", inputs_s)):
            s8, s10 = getter()["small_rows"][8], getter()["small_rows"][10]
            d10 = (s10 - s8) / 10
            override[state] = (s10 + d10, s10 + d10 + d10 / 10)
    out = run(a.rows, override=override)
    text = report(out)
    print(text, end="")
    if a.dry_run:
        return 0
    if not out["all_guards_pass"]:
        print("rule SQ1 gives no value; nothing written")
        return 1
    outdir = pathlib.Path(a.outdir)
    (outdir / VALUE_FILE.name).write_text(json.dumps(out, indent=1) + "\n")
    (outdir / OUTPUT_FILE.name).write_text(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
