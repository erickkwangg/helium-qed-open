#!/usr/bin/env python3
"""Task W5, run 68: rule PT3, rule PT1's transformed 3P^o (Q_B) and 1P^o (Q_C) rows of helium 2^3P at Omega = 10
with the quadrature order raised from 8 to 10: why PT2's check D failed, and PT1's quadrature term at Omega = 10
(every number from it is an **estimate**; PT3 gives no value).

    OMP_NUM_THREADS=2 python helium/w5/pt3_quadrature_omega10_p.py row     # the production row (10, 10)
    python helium/w5/pt3_quadrature_omega10_p.py reading                   # rule PT3, applied once

Why. Rule PT2 (W5 run 67) ran PT1's row at (Omega, order) = (12, 8) and gave no value: PT1's check D failed there.
With u replaced by a basis combination, the transformed sum must equal the plain sum to 1e-3 of the forms' scale;
at Omega = 12 it did so only to 3.0e-3 (1P^o) and 6.7e-4 (3P^o), against 6e-5, 1.1e-4 and 5e-5 at Omega = 6, 8,
10. Run 67's reading (NOTES 76g) blamed the rounding of the double-precision quadrature sums and proposed long
double sums. PT1's own committed rows point instead to the quadrature order:
  - at Omega = 6, raising the order from 8 to 10 cut check D's transformed-equals-plain gap from 5.93e-5 to
    7.43e-7 (80 times) and its s_g part from 1.51e-6 to 1.48e-8 (100 times), while the noise terms (the rows'
    change for a 1e-13 relative change of the vectors, the rounding model) stayed the same to three digits;
  - at Omega = 12 the gap (3.0e-3) is about 600 times what the noise model gives for the same 1P^o row (2.9e-7 on
    a row of 0.057, 5e-6 relative); the sums' rounding is at most of the noise model's size;
  - check D's s_g part, a pure quadrature error (the exact matrices against the quadrature of the same basis
    integrals), grew with the basis: 1.5e-6, 3.0e-6, 9.2e-6, 1.1e-5 at Omega = 6, 8, 10, 12.
So check D's gap reads as the quadrature error of the basis integrals at order 8, amplified by the larger basis.
This rule tests that at Omega = 10, where PT1's order-8 row exists and one order-10 row fits the cloud runner, and
at the same time measures PT1's quadrature term at Omega = 10 (PT1 measured it at Omega = 6 and carried it).

What is computed. Exactly rule PT1's row (pt_transformed_p.row with PT1's settings: quadrature ea_prime.log_rule,
double precision, chunk 1500, noise size 1e-13 with seed 20261231, check D's y from seed 20261230, check B on),
imported unchanged, at (10, 10). Only the quadrature order is new at this basis.

RULE PT3 (written and pushed before its production row; PREREGISTRATION.md section 2):
  - Production row (Omega, order), fixed now; nothing else counts: (10, 10). Once, two threads, with a host record,
    the thread count and the process's peak memory. PT1's committed rows (6, 8), (8, 8), (10, 8) and (6, 10) are
    read through PT1's loader, not rerun.
  - Checks on the production row; if any of (1) to (6) fails, the rule gives no reading:
    (1) to (5): PT1's checks (1) to (5) (pt1_spin_rows_p.global_checks, unchanged): the norm to 1e-6; check A to
        1e-12; check B to 1e-10; check C to 1e-4 (PT1's limit for order 10); check D (s_g to 1e-4, the
        transformed sum equal to the plain sum to 1e-3 of the forms' scale);
    (6) in place of PT1's check E (PS1 has no row at (10, 10)): (a) pt1_value.json is rule PT1's, its six checks
        pass and both its rows have a value; (b) PT1's committed row (10, 8), read through PT1's loader, gives
        exactly the transformed and plain rows that PT1's value file records, for both variants and both rows;
        (c) the production row has PT1's chunk, noise size and check B setting, the state 2^3P, Omega = 10, order
        10, and the same N and the same energy string as PT1's (10, 8) row (the same state).
    Per variant ('nuclear', 'full'; for 1P^o only 'nuclear', as in PT1), at (10, 10); if (7) or (8) fails, reading 2
    gives nothing for that variant:
    (7) the transformed forms satisfy Cauchy-Schwarz, (Q' x Q)^2 <= (Q x Q)(Q' x Q'), and Q x Q, Q' x Q' < 0;
    (8) the noise term and half the asymmetry are each at most 1 % of |row|.
  - Reading 1, the cause of check D's growth, fixed now. With r_T = the larger over the two forms (3P^o, 1P^o) of
    checkD_T_rel(10, 10) / checkD_T_rel(10, 8), and r_sg = checkD_sg_dev(10, 10) / checkD_sg_dev(10, 8) (the
    variants share these numbers):
      (Q) "quadrature order": r_T <= 0.1 and r_sg <= 0.1. Order 10 cuts check D's gap at least tenfold at
          Omega = 10, so the gap at order 8 is mostly quadrature error, and PT2's failure at Omega = 12 is read as
          the quadrature order, not rounding. The next step is then PT1's row at (12, 10), under a new rule pushed
          before it.
      (N) "not shown": otherwise. The quadrature order is not shown to be the main cause.
  - Reading 2, PT1's quadrature term at Omega = 10, fixed now. For each row and variant: q10 = V(10, 10) - V(10, 8)
    of the transformed row, against the part of PT1's u meant to cover it, PT1's quadrature term (twice
    |V(6, 10) - V(6, 8)|) plus PT1's noise term at (10, 8), both from pt1_value.json:
      (S) "covered": 2 |q10| <= PT1's quadrature term + PT1's noise term;
      (U) "understated": otherwise; then reported: 2 |q10| - (that sum), the amount by which PT1's u would grow
          if 2 |q10| replaced its quadrature term, and that amount as a fraction of PT1's u.
  - As information (no part of a reading): the plain rows' change with the order, plain(10, 10) - plain(10, 8);
    check C at both orders; the noise terms at both orders; the same numbers at Omega = 6 from PT1's rows.
  - Use: PT3 gives no value and changes no total, table or rule in use; PT1's rows stay the ones in use (S11 to
    S17, the table). If reading 2 is (U) for a row in use (3P^o 'full', 1P^o 'nuclear'), a later rule, pushed
    before its values, may re-apply PT1 with 2 |q10| as the quadrature term. A later rule at (12, 10) may take
    PT3's row as its Omega = 10 row of order 10.
  - Forecast, written now and not part of the rule: the row in 20 to 35 minutes on two threads (PT1's (10, 8) row
    took 874 s, 677 s of it in the quadrature; order 10 took 1.77 times order 8's quadrature time at Omega = 6) and
    under 3 GB; checks (1) to (8) pass; reading 1 (Q), with r_T and r_sg between 1/300 and 1/20 (at Omega = 6:
    1/80 and 1/100); reading 2: |q10| between 1e-9 and 1e-7 for 3P^o 'full' (at Omega = 6, 2.7e-9; check C and
    check D's s_g part grew about fivefold from Omega = 6 to 10), so (U) somewhat more likely than (S) for that
    row (the limit is 6.7e-9 for 2 |q10|), and in either case a change of PT1's u (1.29e-4) below 0.1 %; for
    1P^o, |q10| below 1e-8.

Not blind. Known when this rule was written: PT1's rows, value, u and output (both variants, both rows, both
orders at Omega = 6); PT2's row, checks and output at (12, 8); PS1's plain rows; the printed rows (3P^o -0.008025,
1P^o -0.028515), M3's reading, and that PT1's rows agree with twice the printed values in the per-term table. No
row of PT1's code at (10, 10) had been formed before this rule was pushed.
"""

import argparse
import json
import os
import pathlib
import resource
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ps3_fo_rows_p as ps3  # noqa: E402  (rule PS3: the host record, unchanged)
import pt1_spin_rows_p as pt1  # noqa: E402  (rule PT1: its settings, loader and checks (1) to (5), unchanged)

ROW = (10, 10)
PRODUCTION = (ROW,)
LOWER = (10, 8)  # PT1's committed row at the same basis, order 8
LABELS = pt1.LABELS  # ("3Po", "1Po")
VARIANTS = ("nuclear", "full")
IN_USE = {"3Po": "full", "1Po": "nuclear"}  # the variants PT1's values use
RATIO_LIMIT = 0.1
ROWS_DIR = HERE / "pt3_rows"
VALUE_FILE = HERE / "pt3_reading.json"
OUTPUT_FILE = HERE / "pt3_reading_output.txt"
PT1_CHECKS = ("(1) norm", "(2) check A", "(3) check B", "(4) check C", "(5) check D", "(6) check E")


def row_file(key, directory=ROWS_DIR):
    return pathlib.Path(directory) / f"pt3_O{key[0]}_n{key[1]}.json"


def run_row(omega=ROW[0], n=ROW[1], directory=ROWS_DIR, log=print):
    key = (omega, n)
    if key not in PRODUCTION:
        raise SystemExit(f"{key} is not the production row of rule PT3")
    f = row_file(key, directory)
    if f.exists():
        raise SystemExit(f"{f} exists: rule PT3's row is never rerun")
    f.parent.mkdir(parents=True, exist_ok=True)
    host = ps3.host_record()
    data = pt1.pt.row(omega, n=n, chunk=pt1.CHUNK, noise_eps=pt1.NOISE_EPS, check_b=True, log=log)  # PT1's row code
    data["rule"] = "PT3"
    data["host"] = host
    data["threads"] = os.environ.get("OMP_NUM_THREADS")
    data["peak_rss_kB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    f.write_text(json.dumps(data, indent=1, default=float) + "\n")
    return f


def load_rows(directory=ROWS_DIR):
    f = row_file(ROW, directory)
    if not f.exists():
        raise SystemExit(f"missing production row {f.name}: rule PT3 gives no reading")
    d = json.loads(f.read_text())
    if (d["omega"], d["quadrature_n"]) != ROW or d.get("rule") != "PT3":
        raise SystemExit(f"{f.name} is not the production row {ROW} of rule PT3")
    return {ROW: d}


def load_inputs():
    """PT1's value file and its four committed rows (through PT1's loader, unchanged)."""
    return json.loads(pt1.VALUE_FILE.read_text()), pt1.load_rows()


def input_checks(new, pt1_value, pt1_rows):
    """Check (6), in place of PT1's check E: name -> (passed, detail)."""
    out = {}
    c = pt1_value.get("checks", {})
    ok_a = (pt1_value.get("rule") == "PT1" and sorted(c) == sorted(PT1_CHECKS) and all(c[k][0] is True for k in c)
            and all(pt1_value["rows"][lab]["value"] is not None for lab in LABELS))
    out["(6a) PT1's file"] = (bool(ok_a), "rule PT1, its six checks pass, both rows have a value")
    ok_b = True
    kk = f"{LOWER[0]},{LOWER[1]}"
    for lab in LABELS:
        for var in VARIANTS:
            rec = pt1_value["rows"][lab]["variants"][var]
            r = pt1_rows[LOWER]["rows"][var][lab]
            ok_b = ok_b and rec["rows"][kk] == r["row"] and rec["rows_plain"][kk] == r["row_plain"]
    out["(6b) PT1's committed row"] = (bool(ok_b), "row (10, 8) is the one of PT1's value file")
    q = pt1_rows[LOWER]
    ok_c = (new["chunk"] == pt1.CHUNK and new["noise_eps"] == pt1.NOISE_EPS and new["check_b"] is True
            and new["state"] == "2^3P" and new["omega"] == ROW[0] and new["quadrature_n"] == ROW[1]
            and new["N"] == q["N"] and new["E"] == q["E"])
    out["(6c) settings and state"] = (bool(ok_c), f"chunk {new['chunk']}, noise {new['noise_eps']}, check B "
                                                  f"{new['check_b']}, N {new['N']} (PT1's (10, 8): {q['N']}), "
                                                  f"same energy string: {new['E'] == q['E']}")
    return out


def reading_one(new, lower):
    """Reading 1: r_T, r_sg and the verdict (Q) or (N)."""
    det = {}
    r_t = 0.0
    for lab in LABELS:
        a = new["forms"]["full"][lab]["checkD_T_rel"]
        b = lower["forms"]["full"][lab]["checkD_T_rel"]
        det[lab] = {"checkD_T_rel_order10": a, "checkD_T_rel_order8": b, "ratio": a / b}
        r_t = max(r_t, a / b)
    sg10 = max(new["forms"][v][lab]["checkD_sg_dev"] for v in VARIANTS for lab in LABELS)
    sg8 = max(lower["forms"][v][lab]["checkD_sg_dev"] for v in VARIANTS for lab in LABELS)
    r_sg = sg10 / sg8
    same = all(new["forms"]["full"][lab]["checkD_T_rel"] == new["forms"]["nuclear"][lab]["checkD_T_rel"]
               for lab in LABELS)
    verdict = "Q" if (r_t <= RATIO_LIMIT and r_sg <= RATIO_LIMIT) else "N"
    return {"r_T": r_t, "r_sg": r_sg, "checkD_sg_order10": sg10, "checkD_sg_order8": sg8, "forms": det,
            "variants_share_check_D": bool(same), "verdict": verdict}


def variant_reading(new, pt1_rows, pt1_value, variant, lab):
    """Checks (7) and (8) and reading 2 for one row and variant."""
    x = new["rows"][variant][lab]
    lo = pt1_rows[LOWER]["rows"][variant][lab]
    rec = pt1_value["rows"][lab]["variants"][variant]
    value = x["row"]
    noise = abs(x["row_noise"] - x["row"])
    asym = 0.5 * abs(x["asymmetry"])
    c7 = bool(x["QpQ"] ** 2 <= x["QQ"] * x["QpQp"] and x["QQ"] < 0 and x["QpQp"] < 0)
    c8 = bool(noise <= 0.01 * abs(value) and asym <= 0.01 * abs(value))
    q10 = value - lo["row"]
    quad_pt1 = rec["u_parts"]["quadrature"]
    noise_pt1 = rec["u_parts"]["noise"]
    cover = quad_pt1 + noise_pt1
    u_pt1 = rec["candidate_u"]
    verdict = None
    excess = None
    if c7 and c8:
        verdict = "S" if 2 * abs(q10) <= cover else "U"
        if verdict == "U":
            grow = 2 * abs(q10) - quad_pt1
            excess = {"over_cover": 2 * abs(q10) - cover, "u_growth": grow, "u_growth_fraction": grow / u_pt1}
    om6 = {k: pt1_rows[k]["rows"][variant][lab] for k in ((6, 8), (6, 10))}
    return {"row_order10": value, "row_order8": lo["row"], "q10": q10, "twice_q10": 2 * abs(q10),
            "pt1_quadrature": quad_pt1, "pt1_noise": noise_pt1, "cover": cover, "pt1_u": u_pt1,
            "noise_order10": noise, "half_asymmetry_order10": asym, "check7": c7, "check8": c8,
            "verdict": verdict, "excess": excess,
            "plain_order10": x["row_plain"], "plain_order8": lo["row_plain"],
            "plain_change": x["row_plain"] - lo["row_plain"],
            "omega6": {"q6": om6[(6, 10)]["row"] - om6[(6, 8)]["row"],
                       "plain_change": om6[(6, 10)]["row_plain"] - om6[(6, 8)]["row_plain"]}}


def apply_rule(rows, pt1_value, pt1_rows):
    """Rule PT3 on its row, PT1's value file and PT1's committed rows. Returns (result, text)."""
    new = rows[ROW]
    lower = pt1_rows[LOWER]
    checks = pt1.global_checks({ROW: new})
    checks.pop("(6) check E")  # needs a PS1 row at the same basis and order; replaced by (6a) to (6c)
    checks.update(input_checks(new, pt1_value, pt1_rows))
    ok_all = all(p for p, _ in checks.values())
    r1 = reading_one(new, lower) if ok_all else None
    r2 = {}
    for lab in LABELS:
        r2[lab] = {}
        for var in VARIANTS:
            if lab == "1Po" and var == "full":
                continue
            y = variant_reading(new, pt1_rows, pt1_value, var, lab)
            if not ok_all:
                y["verdict"], y["excess"] = None, None
            r2[lab][var] = y
    om6 = {lab: {"checkD_T_rel": [pt1_rows[k]["forms"]["full"][lab]["checkD_T_rel"] for k in ((6, 8), (6, 10))],
                 "checkC_rel": [pt1_rows[k]["forms"]["full"][lab]["checkC_rel"] for k in ((6, 8), (6, 10))]}
           for lab in LABELS}
    info = {lab: {"checkC_rel_order8": lower["forms"]["full"][lab]["checkC_rel"],
                  "checkC_rel_order10": new["forms"]["full"][lab]["checkC_rel"],
                  "omega6_order8_order10": om6[lab]} for lab in LABELS}
    lines = ["Rule PT3 (W5 run 68): PT1's transformed 3P^o (Q_B) and 1P^o (Q_C) rows of 2^3P at Omega = 10, "
             "quadrature order 10 against order 8 (estimates; no value)", ""]
    lines.append(f"Production row (10, 10): N {new['N']}, {new['seconds']} s (matrices {new['seconds_matrices']} s, "
                 f"quadrature {new['seconds_quadrature']} s), threads {new.get('threads')}, peak "
                 f"{new.get('peak_rss_kB', 0) / 1e6:.2f} GB")
    lines.append("Checks:")
    for name, (p, detail) in checks.items():
        lines.append(f"  {name}: {'pass' if p else 'FAIL'} ({detail})")
    lines.append("")
    if r1 is None:
        lines.append("A check (1) to (6) fails: rule PT3 gives no reading.")
    else:
        lines.append("Reading 1 (check D's growth): transformed = plain gap, order 10 / order 8 at Omega = 10")
        for lab, d in r1["forms"].items():
            lines.append(f"    {lab}: {d['checkD_T_rel_order10']:.2e} / {d['checkD_T_rel_order8']:.2e} = "
                         f"{d['ratio']:.3g}")
        lines.append(f"    s_g part: {r1['checkD_sg_order10']:.2e} / {r1['checkD_sg_order8']:.2e} = {r1['r_sg']:.3g}")
        name = {"Q": "quadrature order", "N": "not shown"}[r1["verdict"]]
        lines.append(f"  => r_T = {r1['r_T']:.3g}, r_sg = {r1['r_sg']:.3g} (limit {RATIO_LIMIT}): "
                     f"reading ({r1['verdict']}), {name}")
    lines.append("")
    lines.append("Reading 2 (PT1's quadrature term at Omega = 10): q10 = V(10, 10) - V(10, 8)")
    for lab in LABELS:
        for var, y in r2[lab].items():
            use = " (in use)" if IN_USE[lab] == var else ""
            lines.append(f"  {lab} '{var}'{use}: V(10,10) {y['row_order10']:.12f}, V(10,8) {y['row_order8']:.12f}, "
                         f"q10 {y['q10']:+.3e} (Omega = 6: {y['omega6']['q6']:+.3e})")
            lines.append(f"    2|q10| {y['twice_q10']:.2e} against PT1's quadrature {y['pt1_quadrature']:.2e} + noise "
                         f"{y['pt1_noise']:.2e} = {y['cover']:.2e}; checks (7) {'pass' if y['check7'] else 'FAIL'}, "
                         f"(8) {'pass' if y['check8'] else 'FAIL'}; noise at order 10 {y['noise_order10']:.2e}")
            if y["verdict"] is None:
                lines.append("    => no reading")
            elif y["verdict"] == "S":
                lines.append("    => reading (S), covered")
            else:
                e = y["excess"]
                lines.append(f"    => reading (U), understated: PT1's u {y['pt1_u']:.3e} would grow by "
                             f"{e['u_growth']:.2e} ({100 * e['u_growth_fraction']:.3g} %)")
            lines.append(f"    plain: order 10 - order 8 = {y['plain_change']:+.3e} (Omega = 6: "
                         f"{y['omega6']['plain_change']:+.3e})")
    lines.append("")
    lines.append("As information: check C at Omega = 10, order 8 -> 10; at Omega = 6 (PT1), check D's gap and check C, "
                 "order 8 -> 10")
    for lab, d in info.items():
        o = d["omega6_order8_order10"]
        lines.append(f"    {lab}: check C {d['checkC_rel_order8']:.2e} -> {d['checkC_rel_order10']:.2e}; Omega = 6: "
                     f"check D {o['checkD_T_rel'][0]:.2e} -> {o['checkD_T_rel'][1]:.2e}, check C "
                     f"{o['checkC_rel'][0]:.2e} -> {o['checkC_rel'][1]:.2e}")
    lines.append("")
    lines.append("Every number here is an estimate; no printed value is used or compared here. PT3 gives no value.")
    return {"rule": "PT3", "checks": {k: [bool(p), d] for k, (p, d) in checks.items()},
            "reading_1": r1, "reading_2": r2, "information": info,
            "row_seconds": new["seconds"], "row_N": new["N"]}, "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("row")
    sub.add_parser("reading")
    args = ap.parse_args(argv)
    if args.cmd == "row":
        print(run_row())
        return
    if VALUE_FILE.exists():
        raise SystemExit(f"{VALUE_FILE} exists: rule PT3 is applied once")
    rows = load_rows()
    pt1_value, pt1_rows = load_inputs()
    data, text = apply_rule(rows, pt1_value, pt1_rows)
    VALUE_FILE.write_text(json.dumps(data, indent=1) + "\n")
    OUTPUT_FILE.write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
