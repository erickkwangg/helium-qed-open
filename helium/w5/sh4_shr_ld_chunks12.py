#!/usr/bin/env python3
"""Task W5, run 61: rule SH4, the rounding of rule SH2's value row of S_HR(2^3S) measured directly, by two more
groupings of its long-double sums (a measurement, no value of S_HR).

    python helium/w5/sh4_shr_ld_chunks12.py row --chunk 200    # then --chunk 300; each row once, never rerun
    python helium/w5/sh4_shr_ld_chunks12.py reading            # rule SH4 on its rows and SH2's committed rows

Why. Rule SH3 (sh3_shr_double12.py, same run) gave no reading: its check 5 failed. SH2's two Omega = 12 rows in
SH1's double-precision code differ from SH2's long-double rows by +4.2e-3 (chunk 250) and -6.0e-3 (chunk 150), so
the double row is not a small perturbation of the long-double one, and SH3's scaling by 2^-11 was not to be read.
What SH3's committed outputs show (read after its reading, so this rule is not blind to them):
  - SH1's noise draws at 1e-12 on the double rows are 0.99e8 to 1.07e8 times SH2's draws at 1e-16 on the long-double
    rows, for all three draws (the same seed) and both chunks: the sum responds to independent perturbations of the
    components quadratically, (1e4)^2, not linearly. So SH2's noise term is set by the square of its assumed size
    (1e-16, about 1,850 long-double unit roundoffs).
  - In double, regrouping the sums (chunk 150 against 250) moves the value by -1.0e-2, as much as the whole
    difference from long double (4 to 6e-3): regrouping samples the double row's rounding in full.
  - SH2's own regrouping in long double moves it by 3.0e-10: one sample.
So the rounding of SH2's value row can be measured without any scaling, by more groupings of its long-double sums.
That is what SH4 does.

Not blind: SH2's rows and values, SQ1's value and u, SH3's rows and output, and the printed S_HR of 2^3S were known.
No long-double row at chunk 200 or 300 had been formed before this rule was pushed.

RULE SH4 (written after SH3's output and pushed before either of its rows existed):
  - Rows, fixed now: SH2's long-double row (`sh2_shr_ld.shr_row_ld`, unchanged, its noise draws at 1e-16) at
    (Omega, order, chunk) = (12, 8, 200) and (12, 8, 300), ea_prime.log_rule; one process and one thread each; each
    row once, never rerun; each file records the host (sp11_shr_p_chunk14.host_info) and the thread setting.
  - Inputs: SH2's committed rows (12, 8, 250), (12, 8, 150) and (10, 8, 250) and its value file; SH3's reading file.
  - Measured: the transformed S_HR of the four long-double rows at chunk 150, 200, 250 and 300 (two of SH4, two of
    SH2); S = their spread (largest minus smallest); the same for every stored form (a reading).
  - Reading, fixed now, with D12 = SH2's Omega step (-7.037e-5):
      (A) S <= |D12|/10: the rounding of SH2's value row, sampled by four groupings of its sums, is far below its
          Omega step; SH2's noise model overstates it (by 1.90e-4/S); S_HR(2^3S)'s u is then set by its basis step;
      (B) S >= |D12|/2: the rounding is of the size of the Omega step; finer sums (double-double) would be next;
      (C) otherwise, undecided.
  - A forecast written into the rule, not part of it: S of about 1e-10 to 1e-9 if the rows respond to their rounding
    quadratically, as the noise draws do; about 5e-6 if they responded linearly (2^-11 x SH3's double regrouping).
  - Checks; if one fails, no reading:
      (1) each row is the named row: Omega 12, order 8, rule log, its chunk, long double with noise size 1e-16, N and
          E equal to SH2's value row's, a host record with one thread;
      (2) SH2's per-row checks on each new row: <H_R'>/(2 Z Q1) - 1 within 1e-6, |<H_R> - E4| <= 1e-4,
          |<psi|g>| < 1e-6, Cauchy-Schwarz ratios in (0, 1] (plain and transformed forms);
      (3) the integrals over the state alone equal SH2's value row's (SH2's two rows agree to 1e-12 in these):
          H_R, H_R_prime, H_R_prime_direct, Q_mean, Q_f, Q_fprime, Q_g within 1e-10; norm_ratio within 1e-13;
          psi_g within 1e-13; psi_g_direct within 1e-15;
      (4) SH2's committed inputs as stated (SH3's check 4);
      (5) SH3's reading file is its committed result: rule SH3, no reading, checks 1 to 4 passing, check 5 failing.
  - Use: SH4 changes no value, u, total or table. A later rule may put S in place of SH2's noise term in
    S_HR(2^3S)'s u (SQ1's 2^3S entry) only if SH4's reading is (A), and only together with the owner's decision on
    how S_HR's u is set when the basis steps do not fall (NOTES 69h item 2), as SH3's use clause says.
A rule that gives no reading is not changed afterwards.
Everything here is an **estimate**.
"""

import argparse
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sh1_shr as sh1  # noqa: E402
import sh2_shr_ld as sh2  # noqa: E402
import sh3_shr_double12 as sh3  # noqa: E402

OMEGA, ORDER = 12, 8
CHUNKS = (200, 300)
SH2_CHUNKS = (150, 250)
ALL_CHUNKS = (150, 200, 250, 300)
ROWS_SUBDIR = "sh4_rows"
READING_NAME = "sh4_reading.json"
OUTPUT_NAME = "sh4_reading_output.txt"
A_FRACTION, B_FRACTION = 0.1, 0.5
STATE_TOLERANCES = {"H_R": 1e-10, "H_R_prime": 1e-10, "H_R_prime_direct": 1e-10, "Q_mean": 1e-10, "Q_f": 1e-10,
                    "Q_fprime": 1e-10, "Q_g": 1e-10, "norm_ratio": 1e-13, "psi_g": 1e-13, "psi_g_direct": 1e-15}
FORMS = sh3.FORMS
SH3_CHECKS = ("1_rows", "2_row_checks", "3_state_integrals", "4_sh2_inputs", "5_small_perturbation")


def row_file(chunk, base=HERE):
    return pathlib.Path(base) / ROWS_SUBDIR / f"omega{OMEGA}_n{ORDER}_chunk{chunk}.json"


def run_row(chunk, base=HERE, log=print):
    if chunk not in CHUNKS:
        raise SystemExit(f"rule SH4's rows have chunk {CHUNKS[0]} or {CHUNKS[1]}, not {chunk}")
    f = row_file(chunk, base)
    if f.exists():
        raise SystemExit(f"{f} exists: rule SH4's rows are never rerun")
    f.parent.mkdir(parents=True, exist_ok=True)
    host = sh3.host_record()
    row = sh2.shr_row_ld(OMEGA, n=ORDER, chunk=chunk, rule="log", log=log)
    row["host"] = host
    f.write_text(json.dumps({"label": "helium 2^3S: S_HR = <H_R' psi|G'|H_R psi>, rule SH2's long-double code at "
                                      "two more chunk sizes; estimates, rule SH4's rows "
                                      "(helium/w5/sh4_shr_ld_chunks12.py)", "rows": [row]}, indent=1) + "\n")
    return f


def classify(S, d12):
    if S <= A_FRACTION * abs(d12):
        return "A"
    if S >= B_FRACTION * abs(d12):
        return "B"
    return "C"


READINGS = {
    "A": "(A) the rounding of SH2's value row, sampled by four groupings of its long-double sums, is far below its "
         "Omega step: SH2's noise model overstates it, and S_HR(2^3S)'s u is set by its basis step, whose last two "
         "values do not fall; a later rule may use S only with the owner's decision on how S_HR's u is set "
         "(NOTES 69h item 2)",
    "B": "(B) the rounding is of the size of the Omega step; next, finer sums (double-double, new code)",
    "C": "(C) undecided: the spread lies between a tenth and a half of the Omega step",
}


def apply_rule(new, lng, sh2_val, sh2_10, sh3_read, q1=None, e4=None):
    """Rule SH4. new: {200: row, 300: row} (SH4's rows); lng: {150: row, 250: row} (SH2's committed rows); sh2_val:
    SH2's value file; sh2_10: SH2's (10, 8, 250) row; sh3_read: SH3's reading file. Returns (result, lines)."""
    lines, checks = [], {}
    missing = [f"SH4 chunk {c}" for c in CHUNKS if new.get(c) is None]
    missing += [f"SH2 chunk {c}" for c in SH2_CHUNKS if lng.get(c) is None]
    missing += [n for n, v in (("SH2 value file", sh2_val), ("SH2 (10, 8, 250)", sh2_10),
                               ("SH3 reading file", sh3_read)) if v is None]
    if missing:
        return {"rule": "SH4", "reading": None, "reason": f"missing inputs: {missing}"}, [f"missing inputs: {missing}"]
    if q1 is None:
        q1 = sh1.h3_q1()
    if e4 is None:
        e4 = float(json.loads(sh1.R3_E4.read_text())["values"]["E4"])
    Z = sh1.so.Z
    ref = lng[250]

    ok1, why1 = True, []
    for c in CHUNKS:
        d = new[c]
        host = d.get("host") or {}
        good = (d.get("omega") == OMEGA and d.get("quadrature_n") == ORDER and d.get("rule") == "log"
                and d.get("chunk") == c and d.get("arithmetic") == "longdouble" and d.get("noise_eps") == 1e-16
                and d.get("N") == ref.get("N") and d.get("E") == ref.get("E")
                and bool(host.get("cpu")) and str(host.get("omp_num_threads")) == "1")
        ok1 = ok1 and good
        why1.append(f"chunk {c}: N {d.get('N')}, E {d.get('E')}, host {host.get('cpu')}, threads "
                    f"{host.get('omp_num_threads')}: {'ok' if good else 'NOT the named row'}")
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
    for c in CHUNKS:
        for k, tol in STATE_TOLERANCES.items():
            diff = abs(float(new[c][k]) - float(ref[k]))
            worst[k] = max(worst.get(k, 0.0), diff)
            ok3 = ok3 and diff <= tol
    checks["3_state_integrals"] = ok3
    lines.append("check 3, |new row - SH2's value row| of the integrals over the state (largest over both rows): "
                 + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))

    st = sh2_val.get("steps", {})
    up = sh2_val.get("u_parts", {})
    d12_rows = float(lng[250]["S_HR_transformed"]) - float(sh2_10["S_HR_transformed"])
    ok4 = (sh2_val.get("rule") == "SH2" and sh2_val.get("all_checks_pass") is True
           and len(sh2_val.get("checks", {})) == 6 and all(sh2_val["checks"].values())
           and sh2_val.get("value_row") == [OMEGA, ORDER, 250] and sh2_val.get("S_HR") == sh3.SH2_STATED["value"]
           and up.get("noise") == sh3.SH2_STATED["noise"] and up.get("rounding") == sh3.SH2_STATED["rounding"]
           and abs(st.get("omega_10_to_12", 0.0) - sh3.SH2_D12) <= 5e-9
           and abs(st.get("omega_10_to_12", 0.0) - d12_rows) <= 1e-11)
    checks["4_sh2_inputs"] = ok4
    lines.append(f"check 4, SH2's file: value {sh2_val.get('S_HR')}, noise {up.get('noise')}, rounding "
                 f"{up.get('rounding')}, Omega step {st.get('omega_10_to_12', float('nan')):+.6e} "
                 f"(from its rows {d12_rows:+.6e})")

    c3 = sh3_read.get("checks", {})
    ok5 = (sh3_read.get("rule") == "SH3" and sh3_read.get("reading") is None and sh3_read.get("all_checks_pass") is False
           and tuple(c3) == SH3_CHECKS and all(c3[k] for k in SH3_CHECKS[:4]) and c3[SH3_CHECKS[4]] is False)
    checks["5_sh3_reading"] = ok5
    lines.append(f"check 5, SH3's file: rule {sh3_read.get('rule')}, reading {sh3_read.get('reading')}, checks "
                 + ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in c3.items()))
    ok = all(checks.values())
    lines.append("checks: " + ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in checks.items()))

    rows = {150: lng[150], 200: new[200], 250: lng[250], 300: new[300]}
    vals = {c: float(rows[c]["S_HR_transformed"]) for c in ALL_CHUNKS}
    S = max(vals.values()) - min(vals.values())
    noise_model = max(lng[250]["noise_changes"])
    forms = {}
    for k in FORMS:
        v = {c: float(rows[c][k]) for c in ALL_CHUNKS}
        forms[k] = {"minus_chunk250": {str(c): v[c] - v[250] for c in ALL_CHUNKS if c != 250},
                    "spread": max(v.values()) - min(v.values())}
    dd = sh3_read.get("double_regrouping")
    reading = classify(S, sh3.SH2_D12) if ok else None
    result = {
        "rule": "SH4", "checks": checks, "all_checks_pass": ok, "reading": reading,
        "reading_text": READINGS[reading] if ok else None,
        "S_HR_long_double": {str(c): rows[c]["S_HR_transformed"] for c in ALL_CHUNKS},
        "minus_chunk250": {str(c): vals[c] - vals[250] for c in ALL_CHUNKS if c != 250},
        "S_spread": S, "S_over_D12": S / abs(sh3.SH2_D12), "D12": sh3.SH2_D12,
        "sh2_noise_model": noise_model, "noise_model_over_S": noise_model / S if S else None,
        "sh3_double_regrouping": dd,
        "noise_draws_1e-16": {str(c): rows[c]["noise_changes"] for c in ALL_CHUNKS},
        "forms": forms,
        "hosts": {str(c): new[c].get("host") for c in CHUNKS},
        "seconds": {str(c): new[c].get("seconds") for c in CHUNKS},
        "label": "estimates; a measurement of the rounding of SH2's value row, no value of S_HR; rule SH4 applied "
                 "once; not blind",
    }
    lines.append("")
    lines.append("transformed S_HR at Omega = 12, order 8, long double (chunks 200 and 300: SH4's rows; 150 and 250: "
                 "SH2's committed rows):")
    for c in ALL_CHUNKS:
        lines.append(f"  chunk {c}: {rows[c]['S_HR_transformed']}" + ("" if c == 250 else
                                                                        f"  (minus chunk 250: {vals[c] - vals[250]:+.3e})"))
    lines.append(f"S = spread of the four = {S:.3e} = {S / abs(sh3.SH2_D12):.2e} |D12| (D12 = {sh3.SH2_D12:+.4e})")
    if S:
        lines.append(f"SH2's noise model (1e-16) {noise_model:.3e} = {noise_model / S:.3g} S")
    if dd is not None and S:
        lines.append(f"SH3's regrouping in double (chunk 150 - 250) {dd:+.3e} = {abs(dd) / S:.3g} S")
    lines.append("every stored form, minus chunk 250 at chunk 150, 200, 300; spread:")
    for k, v in forms.items():
        m = v["minus_chunk250"]
        lines.append(f"  {k:26s} {m['150']:+.3e} {m['200']:+.3e} {m['300']:+.3e}; {v['spread']:.3e}")
    lines.append("noise draws at 1e-16 (SH2's model, the same seed): "
                 + "; ".join(f"chunk {c}: " + ", ".join(f"{x:.4e}" for x in rows[c]["noise_changes"])
                             for c in ALL_CHUNKS))
    lines.append("")
    lines.append(f"reading: {READINGS[reading]}" if ok else "rule SH4 gives no reading: a check failed")
    lines.append("No value, u, total or table changes (rule SH4's use clause).")
    return result, lines


def load_inputs(base=HERE):
    new = {c: sh3.first_row(sh3.load_json(row_file(c, base))) for c in CHUNKS}
    lng = {c: sh3.first_row(sh3.load_json(sh3.sh2_row_file(c))) for c in SH2_CHUNKS}
    sh2_val = sh3.load_json(sh2.VALUE_FILE)
    sh2_10 = sh3.first_row(sh3.load_json(sh2.ROWS_DIR / "omega10_n8_chunk250.json"))
    sh3_read = sh3.load_json(HERE / sh3.READING_NAME)
    return new, lng, sh2_val, sh2_10, sh3_read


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
        raise SystemExit(f"{jf} or {tf} exists: rule SH4 is applied once")
    result, lines = apply_rule(*load_inputs(base))
    jf.write_text(json.dumps(result, indent=1) + "\n")
    text = ["W5 run 61: rule SH4, the rounding of SH2's value row of S_HR(2^3S) by two more groupings of its "
            "long-double sums (helium/w5/sh4_shr_ld_chunks12.py); estimates; a measurement, no value; not blind"] + lines
    tf.write_text("\n".join(text) + "\n")
    print("\n".join(text))


if __name__ == "__main__":
    main()
