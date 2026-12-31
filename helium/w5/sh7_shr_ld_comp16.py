#!/usr/bin/env python3
"""Task W5, run 63: rule SH7, a fourth basis step of S_HR(2^3S): rule SH6's compensated long-double row at
Omega = 16 (N = 1413), with a regrouped row beside it to measure its rounding (a measurement, no value of S_HR).

    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python helium/w5/sh7_shr_ld_comp16.py row --chunk 250   # and 150
    python helium/w5/sh7_shr_ld_comp16.py reading      # rule SH7 on its rows, SH6's rows and reading, SH2's row

Why. Rule SH6 (sh6_shr_ld_comp14.py, run 62) gave reading (F): with compensated sums, the steps of S_HR(2^3S) in
basis size are D10 = -7.57e-5, D12 = -7.04e-5, D14c = -4.54e-5, so the third step is 0.646 of the second, just
inside the line 2/3 (NOTES 71e, 71f). Three steps are a short series; NOTES 71j item 3 names a fourth step, at
Omega = 16 with compensated sums, to test that ratio. This rule is that step.

A forecast written into the rule, not part of it. Rounding may decide this row. SH2's noise model (the change of
S_HR when every component of both right-hand sides is multiplied by 1 + 1e-16 x a standard normal) grew from
2.6e-8 at Omega = 10 to 1.9e-4 at 12 and 1.6 at 14, about 7,500 and 8,500 times per basis step, and SH3 found the
sum responds to such perturbations quadratically (NOTES 70c). The real rounding of the sums grew faster: SH2's
sequential sums moved the value by 3.0e-10 at Omega = 12 and 4.0e-5 at 14 (1.3e5 times). SH6's compensated sums
moved it by R14c = 2.5e-7 at Omega = 14. If the amplification grows again by 1e4 to 1e5, R16c is of order 1e-3
to 1e-2, far above a step of about 3e-5 (0.65 D14c), and the reading is (R): long double would then end at
Omega = 14 for this sum, and a fourth step needs finer arithmetic. If R16c stays below |D16c|/2, the step is read.
Forecast: (R), with R16c between 1e-4 and 1e-1 and SH2's noise model at Omega = 16 between 1e2 and 1e5.

Not blind: SH1's to SH6's rows, readings and values, SQ1's value and u, the printed S_HR of 2^3S and the per-term
table were known. No row of S_HR(2^3S) at Omega = 16 had been formed before this rule was pushed.

RULE SH7 (pushed before either of its rows existed):
  - Rows, fixed now: rule SH6's row (`sh6_shr_ld_comp14.shr_row_comp`: SH2's row function with SH6's compensated
    sums, unchanged) at (Omega, order, chunk) = (16, 8, 250) and (16, 8, 150), ea_prime.log_rule; one process and
    one thread each; each row once, never rerun; each file records the host (SH3's host record), the thread
    setting, the summation and the process's peak memory.
  - Inputs: SH6's two rows and its reading file; SH2's committed (12, 8, 250) row; H3's Q1 at Omega = 16; R3's E4.
  - Measured: D16c = t(16, 8, 250) - t(14, 8, 250), with t the compensated rows (this rule's and SH6's);
    r = D16c / D14c with D14c = -4.543e-5 from SH6's reading file; R16c = |t(16, 8, 150) - t(16, 8, 250)|; as
    information, the step at chunk 150, every stored form's step and regrouping, and SH2's noise model at
    Omega = 16 with its ratio to Omega = 14's.
  - Reading, fixed now, only if every check passes (SH5's and SH6's four readings, one step on):
      (R) R16c >= |D16c|/2: the rounding is of the step's size; D16c is not read as a basis step; long-double
          sums end at Omega = 14 for this sum; next, the row in finer arithmetic (double-double products and sums,
          new code; the DGX Spark);
      otherwise, by r: (F) 0 < r <= 2/3: the steps keep falling by at least a third; (N) r > 2/3: the fourth step
      does not fall by a third; (O) r <= 0: the step changes sign.
  - Checks; if one fails, no reading:
      (1) each row is the named row: Omega 16, order 8, rule log, its chunk, long double with noise size 1e-16,
          SH6's summation, N = 1413, the same E in both rows, a host record with one thread;
      (2) SH2's per-row checks on each row (<H_R'> = 2 Z Q1 with H3's Q1 at Omega = 16 to 1e-6 relative,
          |<H_R> - E4| <= 1e-4, |<psi|g>| < 1e-6, Cauchy-Schwarz for the plain and transformed forms);
      (3) the integrals over the state alone agree between the two rows (SH5's tolerances);
      (4) SH6's reading file is its committed result: rule SH6, all six checks passing, reading (F), its compensated
          values equal to SH6's rows, and its D14c equal to t(14, 8, 250) - s(12, 8, 250) from the rows;
      (5) the plain diagonal sums <f|G'|f> and <f'|G'|f'> fall from Omega = 14 to 16 (chunk 250);
      (6) the energy falls from Omega = 14 to 16.
  - Use: SH7 changes no value, u, total or table; SQ1's S_HR(2^3S) and its u stay in use. A later rule may use
    SH7's rows only together with the owner's decision on how S_HR's u is set (NOTES 70j item 2, 71j item 2), as
    SH5's and SH6's use clauses say.
A rule that gives no reading is not changed afterwards.
Everything here is an **estimate**.
"""

import argparse
import decimal
import json
import pathlib
import resource
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sh1_shr as sh1  # noqa: E402
import sh3_shr_double12 as sh3  # noqa: E402
import sh5_shr_ld_omega14 as sh5  # noqa: E402
import sh6_shr_ld_comp14 as sh6  # noqa: E402

OMEGA, ORDER = 16, 8
N_EXPECTED = 1413
CHUNKS = sh6.CHUNKS
VALUE_CHUNK = sh6.VALUE_CHUNK
SUMMATION = sh6.SUMMATION
SH6_D14C = -4.543e-5
ROWS_SUBDIR = "sh7_rows"
READING_NAME = "sh7_reading.json"
OUTPUT_NAME = "sh7_reading_output.txt"
FORMS = sh5.FORMS
STATE_TOLERANCES = sh5.STATE_TOLERANCES
READINGS = {
    "R": "(R) the rounding is of the step's size at Omega = 16 with compensated sums: D16c is not read as a basis "
         "step; long-double sums end at Omega = 14 for this sum; next, the row in finer arithmetic (double-double "
         "products and sums, new code; the DGX Spark)",
    "F": "(F) the steps keep falling by at least a third: twice the last step would cover a geometric tail; a later "
         "rule may use this only with the owner's decision on how S_HR's u is set (NOTES 70j item 2)",
    "N": "(N) the fourth step does not fall by a third: twice the last step is not shown to cover the tail; the "
         "owner's question on S_HR's u (NOTES 70j item 2) stands for both states",
    "O": "(O) the fourth step changes sign: the convergence is not monotonic at these bases; the owner's question on "
         "S_HR's u (NOTES 70j item 2) stands",
}


def row_file(chunk, base=HERE):
    return pathlib.Path(base) / ROWS_SUBDIR / f"omega{OMEGA}_n{ORDER}_chunk{chunk}.json"


def run_row(chunk, base=HERE, log=print):
    if chunk not in CHUNKS:
        raise SystemExit(f"rule SH7's rows have chunk {CHUNKS[0]} or {CHUNKS[1]}, not {chunk}")
    f = row_file(chunk, base)
    if f.exists():
        raise SystemExit(f"{f} exists: rule SH7's rows are never rerun")
    f.parent.mkdir(parents=True, exist_ok=True)
    host = sh3.host_record()
    row = sh6.shr_row_comp(OMEGA, n=ORDER, chunk=chunk, rule="log", log=log)
    row["host"] = host
    row["peak_rss_kB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    f.write_text(json.dumps({"label": "helium 2^3S: S_HR = <H_R' psi|G'|H_R psi>, rule SH6's compensated long-double "
                                      "row at Omega = 16; estimates, rule SH7's rows (helium/w5/sh7_shr_ld_comp16.py)",
                             "rows": [row]}, indent=1) + "\n")
    return f


def apply_rule(new, old, sh6_read, ref, q1=None, e4=None):
    """Rule SH7. new: {250: row, 150: row} (SH7's rows); old: {250: row, 150: row} (SH6's rows); sh6_read: SH6's
    reading file; ref: SH2's (12, 8, 250) row. Returns (result, lines)."""
    lines, checks = [], {}
    missing = [f"SH7 chunk {c}" for c in CHUNKS if new.get(c) is None]
    missing += [f"SH6 chunk {c}" for c in CHUNKS if old.get(c) is None]
    missing += [n for n, v in (("SH6 reading file", sh6_read), ("SH2 (12, 8, 250)", ref)) if v is None]
    if missing:
        return {"rule": "SH7", "reading": None, "reason": f"missing inputs: {missing}"}, [f"missing inputs: {missing}"]
    if q1 is None:
        q1 = sh1.h3_q1()
    if e4 is None:
        e4 = float(json.loads(sh1.R3_E4.read_text())["values"]["E4"])
    Z = sh1.so.Z
    e_new = new[VALUE_CHUNK].get("E")

    ok1, why1 = True, []
    for c in CHUNKS:
        d = new[c]
        host = d.get("host") or {}
        good = (d.get("omega") == OMEGA and d.get("quadrature_n") == ORDER and d.get("rule") == "log"
                and d.get("chunk") == c and d.get("arithmetic") == "longdouble" and d.get("noise_eps") == 1e-16
                and d.get("summation") == SUMMATION and d.get("N") == N_EXPECTED and d.get("E") == e_new
                and e_new is not None and bool(host.get("cpu")) and str(host.get("omp_num_threads")) == "1")
        ok1 = ok1 and good
        why1.append(f"chunk {c}: N {d.get('N')}, E {d.get('E')}, summation {d.get('summation')!r}, host "
                    f"{host.get('cpu')}, threads {host.get('omp_num_threads')}: {'ok' if good else 'NOT the named row'}")
    checks["1_rows"] = ok1
    lines.append("check 1, the rows: " + "; ".join(why1))

    ok2, why2 = True, []
    for c in CHUNKS:
        d = new[c]
        f = {k: float(d[k]) for k in FORMS + ("H_R", "H_R_prime")}
        a = f["H_R_prime"] / (2 * Z * q1[OMEGA]) - 1
        b = f["H_R"] - e4
        pg = float(d["psi_g"])
        cs_plain = f["S_HR_plain"] ** 2 / (f["EA_prime_plain"] * f["plain_primeprime"])
        cs_tr = f["S_HR_transformed"] ** 2 / (f["EA_prime_transformed"] * f["T_primeprime_transformed"])
        good = abs(a) <= 1e-6 and abs(b) <= 1e-4 and abs(pg) < 1e-6 and 0 < cs_plain <= 1 and 0 < cs_tr <= 1
        ok2 = ok2 and good
        why2.append(f"chunk {c}: {a:+.2e}, {b:+.2e}, psi_g {pg:+.1e}, CS {cs_plain:.9f} / {cs_tr:.9f}")
    checks["2_row_checks"] = ok2
    lines.append("check 2, <H_R'>/(2 Z Q1) - 1, <H_R> - E4, <psi|g>, Cauchy-Schwarz plain / transformed: "
                 + "; ".join(why2))

    ok3, worst = True, {}
    for k, tol in STATE_TOLERANCES.items():
        diff = abs(float(new[CHUNKS[1]][k]) - float(new[CHUNKS[0]][k]))
        worst[k] = diff
        ok3 = ok3 and diff <= tol
    checks["3_state_integrals"] = ok3
    lines.append("check 3, |chunk 150 - chunk 250| of the integrals over the state: "
                 + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))

    c6 = sh6_read.get("checks", {})
    t14 = {c: float(old[c]["S_HR_transformed"]) for c in CHUNKS}
    s12 = float(ref["S_HR_transformed"])
    d14 = sh6_read.get("D14c")
    ok4 = (sh6_read.get("rule") == "SH6" and sh6_read.get("all_checks_pass") is True and sh6_read.get("reading") == "F"
           and len(c6) == 6 and all(c6.values())
           and all(sh6_read.get("S_HR_long_double", {}).get(f"14 (chunk {c}, compensated)") == old[c]["S_HR_transformed"]
                   for c in CHUNKS)
           and all(old[c].get("summation") == SUMMATION and old[c].get("omega") == 14 for c in CHUNKS)
           and ref.get("omega") == 12 and ref.get("chunk") == VALUE_CHUNK
           and isinstance(d14, float) and abs(d14 - (t14[VALUE_CHUNK] - s12)) <= 1e-12
           and abs(d14 - SH6_D14C) <= 5e-9)
    checks["4_sh6_reading"] = ok4
    lines.append(f"check 4, SH6's file: rule {sh6_read.get('rule')}, reading {sh6_read.get('reading')}, D14c {d14}, "
                 "checks " + ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in c6.items()))

    v16, v14 = new[VALUE_CHUNK], old[VALUE_CHUNK]
    ok5 = all(float(v16[q]) < float(v14[q]) for q in ("EA_prime_plain", "plain_primeprime"))
    checks["5_plain_falls"] = ok5
    lines.append("check 5, plain <f|G'|f>, <f'|G'|f'> at Omega 14 and 16: "
                 + "; ".join(f"{float(d['EA_prime_plain']):.9f}, {float(d['plain_primeprime']):.9f}" for d in (v14, v16)))

    try:
        ok6 = decimal.Decimal(str(e_new)) < decimal.Decimal(str(v14.get("E")))
    except decimal.InvalidOperation:
        ok6 = False
    checks["6_energy_falls"] = ok6
    lines.append(f"check 6, E at Omega 14 and 16: {v14.get('E')}, {e_new}")
    ok = all(checks.values())
    lines.append("checks: " + ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in checks.items()))

    t16 = {c: float(new[c]["S_HR_transformed"]) for c in CHUNKS}
    d16 = t16[VALUE_CHUNK] - t14[VALUE_CHUNK]
    r16 = abs(t16[CHUNKS[1]] - t16[VALUE_CHUNK])
    d14f = float(d14) if isinstance(d14, float) else SH6_D14C
    r = d16 / d14f
    noise16, noise14 = max(v16["noise_changes"]), max(v14["noise_changes"])
    r14c = abs(t14[CHUNKS[1]] - t14[VALUE_CHUNK])
    forms = {k: {"step_14_to_16": float(v16[k]) - float(v14[k]),
                 "regrouping_150_minus_250": float(new[CHUNKS[1]][k]) - float(v16[k])} for k in FORMS}
    reading = sh5.classify(d16, d14f, r16) if ok else None
    result = {
        "rule": "SH7", "checks": checks, "all_checks_pass": ok, "reading": reading,
        "reading_text": READINGS[reading] if ok else None,
        "S_HR_long_double": {"12 (SH2, chunk 250)": ref["S_HR_transformed"],
                             **{f"14 (chunk {c}, SH6)": old[c]["S_HR_transformed"] for c in CHUNKS},
                             **{f"16 (chunk {c})": new[c]["S_HR_transformed"] for c in CHUNKS}},
        "D14c": d14f, "D16c": d16, "D16c_chunk150": t16[CHUNKS[1]] - t14[CHUNKS[1]], "r": r, "R16c": r16,
        "R16c_over_D16c": r16 / abs(d16) if d16 else None, "R14c": r14c, "R16c_over_R14c": r16 / r14c if r14c else None,
        "noise_model_omega16": noise16, "noise_model_omega14": noise14, "noise_growth_14_to_16": noise16 / noise14,
        "noise_draws_1e-16": {str(c): new[c]["noise_changes"] for c in CHUNKS},
        "forms": forms,
        "hosts": {str(c): new[c].get("host") for c in CHUNKS},
        "seconds": {str(c): new[c].get("seconds") for c in CHUNKS},
        "peak_rss_kB": {str(c): new[c].get("peak_rss_kB") for c in CHUNKS},
        "label": "estimates; a fourth basis step of S_HR(2^3S) at Omega = 16 with compensated long-double sums, a "
                 "measurement, no value of S_HR; rule SH7 applied once; not blind",
    }
    lines.append("")
    lines.append("transformed S_HR, order 8, long double (Omega = 12: SH2's value row; 14: SH6's compensated rows; "
                 "16: this rule's compensated rows):")
    lines.append(f"  Omega 12, chunk 250 (SH2): {ref['S_HR_transformed']}")
    for c in CHUNKS:
        lines.append(f"  chunk {c}: Omega 14 {old[c]['S_HR_transformed']}, Omega 16 {new[c]['S_HR_transformed']} "
                     f"(step {t16[c] - t14[c]:+.4e})")
    lines.append(f"D14c = {d14f:+.4e} (SH6); D16c = {d16:+.4e}; r = D16c/D14c = {r:.4f}")
    lines.append(f"R16c = |chunk 150 - chunk 250| at Omega 16 = {r16:.3e}"
                 + (f" = {r16 / abs(d16):.2e} |D16c|" if d16 else "")
                 + f"; at Omega 14 (SH6) R14c = {r14c:.3e}" + (f"; ratio {r16 / r14c:.3g}" if r14c else ""))
    lines.append("noise model (SH2's three draws at 1e-16, information): Omega 16 "
                 + ", ".join(f"{x:.4e}" for x in v16["noise_changes"])
                 + f"; largest {noise16:.3e}, {noise16 / noise14:.3g} times Omega 14's {noise14:.3e}")
    lines.append("every stored form: step 14 -> 16 (chunk 250), regrouping at 16 (150 - 250):")
    for k, v in forms.items():
        lines.append(f"  {k:26s} {v['step_14_to_16']:+.4e} {v['regrouping_150_minus_250']:+.3e}")
    lines.append("")
    lines.append(f"reading: {READINGS[reading]}" if ok else "rule SH7 gives no reading: a check failed")
    lines.append("No value, u, total or table changes (rule SH7's use clause).")
    return result, lines


def load_inputs(base=HERE):
    new = {c: sh3.first_row(sh3.load_json(row_file(c, base))) for c in CHUNKS}
    old = {c: sh3.first_row(sh3.load_json(sh6.row_file(c))) for c in CHUNKS}
    sh6_read = sh3.load_json(HERE / sh6.READING_NAME)
    ref = sh3.first_row(sh3.load_json(sh3.sh2_row_file(VALUE_CHUNK)))
    return new, old, sh6_read, ref


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    pr = sub.add_parser("row")
    pr.add_argument("--chunk", type=int, required=True)
    pr.add_argument("--outdir", default=str(HERE))
    rd = sub.add_parser("reading")
    rd.add_argument("--outdir", default=str(HERE))
    args = ap.parse_args()
    base = pathlib.Path(args.outdir)
    if args.cmd == "row":
        run_row(args.chunk, base)
        return
    jf, tf = base / READING_NAME, base / OUTPUT_NAME
    if jf.exists() or tf.exists():
        raise SystemExit(f"{jf} or {tf} exists: rule SH7 is applied once")
    result, lines = apply_rule(*load_inputs(base))
    jf.write_text(json.dumps(result, indent=1) + "\n")
    text = ["W5 run 63: rule SH7, a fourth basis step of S_HR(2^3S) at Omega = 16 with compensated long-double sums "
            "(helium/w5/sh7_shr_ld_comp16.py); estimates; a measurement, no value; not blind"] + lines
    tf.write_text("\n".join(text) + "\n")
    print("\n".join(text))


if __name__ == "__main__":
    main()
