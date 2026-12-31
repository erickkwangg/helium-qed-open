#!/usr/bin/env python3
"""Task W5, run 61: rule SH3, the rounding of rule SH2's value row of S_HR(2^3S), measured by the same row in double
precision (a measurement, no value of S_HR).

    python helium/w5/sh3_shr_double12.py row --chunk 250     # then --chunk 150; each row once, never rerun
    python helium/w5/sh3_shr_double12.py reading             # rule SH3 on the two rows and SH2's committed rows

Why. S_HR(2^3S) in use is rule SQ1's: SH2's value row (Omega, order, chunk) = (12, 8, 250), long-double basis
sums, carried to quadrature order 14. Its u (3.32e-4) is, added linearly: SH2's noise term 1.90e-4, twice SH2's
Omega step 1.41e-4 (D12 = -7.04e-5), SQ1's order term 8.7e-7 and SH2's rounding term 3.0e-10 (chunk 250 against
150). The noise term is a model of rounding: the largest change of S_HR in three draws when every component of both
right-hand sides is multiplied by 1 + 1e-16 x (standard normal). It is the largest part of S_HR(2^3S)'s u, and
S_HR's u is most of the u of the preregistered 2^3S total (NOTES 69e). For 2^3P the same kind of model was 240 times
the rounding measured at Omega = 10 (SP6: double against long double) and 900 times at Omega = 12 (SP9: regrouped
sums). NOTES 59i and 69h item 4 asked for a measured replacement for 2^3S.

What SH3 measures. SH2's long-double code differs from rule SH1's double-precision code (sh1_shr.py) only in the
arithmetic of the basis-function sums; the functions of the point stay in double in both (SH2's docstring). So the
same row in SH1's code differs from SH2's committed row by the rounding of the double row's basis sums: at Omega = 10
the two codes differ by +2.03e-7 (SH1's (10, 8, 1500) against SH2's (10, 8, 250)), and SH1's own regrouping there
(chunk 1500 against 1000) by -2.4e-7. Long double's unit roundoff is 2^-11 of double's, so the same rounding in long
double is about 2^-11 of the measured difference if the sum responds linearly to it; if it responds more than
linearly, 2^-11 overstates it. SH3 reads that as its estimate. SH2's own regrouping term (3.0e-10) is a second
probe, of the order of the sums only.

Not blind, and it cannot be: SH1's and SH2's rows and values, SQ1's value and u, their Omega = 10 comparison above,
the printed S_HR of 2^3S and the per-term table were known. No row of SH1's code at Omega = 12 had been formed
before this rule was pushed.

RULE SH3 (written and pushed before either of its rows existed):
  - Rows, fixed now: SH1's row (`sh1_shr.shr_row`, unchanged: double precision, its noise draws at 1e-12) at
    (Omega, order, chunk) = (12, 8, 250) and (12, 8, 150), ea_prime.log_rule; one process and one thread each; each
    row once, never rerun; each file records the host (sp11_shr_p_chunk14.host_info) and the thread setting.
  - Inputs: SH2's committed rows (12, 8, 250) and (12, 8, 150) (sh2_rows/), SH2's value file, and SH1's committed
    rows (8, 8, 1500) and (10, 8, 1500) for the Omega steps quoted.
  - Measured, for c = 250 and 150: Delta(c) = s_double(c) - s_long(c), s the transformed S_HR of the row; the same
    difference for every stored form (a reading). R = 2^-11 x max_c |Delta(c)|; M = max(R, |SH2's rounding term|).
  - Reading, fixed now, with D12 = SH2's Omega step (-7.037e-5):
      (A) M <= |D12|/10: the rounding of SH2's value row is far below its Omega step; SH2's noise model overstates it
          (by 1.90e-4/M); S_HR(2^3S)'s u is then set by its basis step;
      (B) M >= |D12|/2: the rounding is of the size of the Omega step: SH2's model is not shown to overstate it;
          finer sums (double-double, new code) would be next;
      (C) otherwise, undecided.
  - Checks; if one fails, no reading:
      (1) each row is the named row: Omega 12, order 8, rule log, its chunk, SH1's double code (no 'arithmetic'
          field), N and E equal to SH2's committed row of the same chunk, a host record with one thread;
      (2) SH2's per-row checks on each double row: <H_R'>/(2 Z Q1) - 1 within 1e-6 (H3's Q1 at Omega = 12),
          |<H_R> - E4| <= 1e-4, |<psi|g>| < 1e-6, Cauchy-Schwarz ratios in (0, 1] (plain and transformed forms);
      (3) the integrals over the state alone equal SH2's row of the same chunk (at Omega = 10 the two codes agree to
          1e-12 in these): H_R, H_R_prime, H_R_prime_direct, Q_mean, Q_f, Q_fprime, Q_g within 1e-9; norm_ratio
          within 1e-12; psi_g within 1e-11; psi_g_direct within 1e-13;
      (4) SH2's committed inputs as stated: its value file's rule SH2 with all six checks passing, value row
          (12, 8, 250), S_HR 203.051122898, noise term 1.90e-04, rounding term 3.00e-10, Omega step -7.037e-5 equal
          to its two rows' difference;
      (5) max_c |Delta(c)| <= 1e-6 x |s_long(250)|: the double row is a small perturbation of the long-double one,
          or the scaling by 2^-11 means nothing.
  - Use: SH3 changes no value, u, total or table. A later rule may put M in place of SH2's noise term in
    S_HR(2^3S)'s u (SQ1's 2^3S entry) only if SH3's reading is (A), and only together with the owner's decision on
    how S_HR's u is set when the basis steps do not fall (NOTES 69h item 2): without the noise term that u rests on
    twice the last Omega step, and 2^3S's last two steps (D10 = -7.57e-5 in SH1's double rows, D12 = -7.04e-5) do
    not fall either.
A rule that gives no reading is not changed afterwards.
Everything here is an **estimate**.
"""

import argparse
import json
import math
import os
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sh1_shr as sh1  # noqa: E402
import sh2_shr_ld as sh2  # noqa: E402

OMEGA, ORDER = 12, 8
CHUNKS = (250, 150)
ROWS_SUBDIR = "sh3_rows"
READING_NAME = "sh3_reading.json"
OUTPUT_NAME = "sh3_reading_output.txt"
SCALE = 2.0 ** -11                 # long double's unit roundoff over double's (64 against 53 mantissa bits)
A_FRACTION, B_FRACTION = 0.1, 0.5
LINEAR_GUARD = 1e-6
SH2_STATED = {"value": "203.051122898", "noise": "1.90e-04", "rounding": "3.00e-10"}
SH2_D12 = -7.037e-5
STATE_TOLERANCES = {"H_R": 1e-9, "H_R_prime": 1e-9, "H_R_prime_direct": 1e-9, "Q_mean": 1e-9, "Q_f": 1e-9,
                    "Q_fprime": 1e-9, "Q_g": 1e-9, "norm_ratio": 1e-12, "psi_g": 1e-11, "psi_g_direct": 1e-13}
FORMS = ("S_HR_transformed", "S_HR_plain", "EA_prime_transformed", "EA_prime_plain", "T_primeprime_transformed",
         "plain_primeprime", "smooth_RR", "smooth_PR", "smooth_RP", "smooth_PP")


def row_file(chunk, base=HERE):
    return pathlib.Path(base) / ROWS_SUBDIR / f"omega{OMEGA}_n{ORDER}_chunk{chunk}.json"


def sh2_row_file(chunk):
    return sh2.ROWS_DIR / f"omega{OMEGA}_n{ORDER}_chunk{chunk}.json"


def load_json(f):
    f = pathlib.Path(f)
    return json.loads(f.read_text()) if f.exists() else None


def first_row(doc):
    return None if doc is None else doc["rows"][0]


def host_record():
    import sp11_shr_p_chunk14 as sp11          # the host record of rules SP11 and SP12
    h = sp11.host_info()
    h["omp_num_threads"] = os.environ.get("OMP_NUM_THREADS")
    h["openblas_num_threads"] = os.environ.get("OPENBLAS_NUM_THREADS")
    return h


def run_row(chunk, base=HERE, log=print):
    if chunk not in CHUNKS:
        raise SystemExit(f"rule SH3's rows have chunk {CHUNKS[0]} or {CHUNKS[1]}, not {chunk}")
    f = row_file(chunk, base)
    if f.exists():
        raise SystemExit(f"{f} exists: rule SH3's rows are never rerun")
    f.parent.mkdir(parents=True, exist_ok=True)
    host = host_record()
    row = sh1.shr_row(OMEGA, n=ORDER, chunk=chunk, rule="log", log=log)
    row["host"] = host
    f.write_text(json.dumps({"label": "helium 2^3S: S_HR = <H_R' psi|G'|H_R psi>, rule SH1's double-precision code "
                                      "on rule SH2's Omega = 12 rows; estimates, rule SH3's rows "
                                      "(helium/w5/sh3_shr_double12.py)", "rows": [row]}, indent=1) + "\n")
    return f


def classify(M, d12):
    if M <= A_FRACTION * abs(d12):
        return "A"
    if M >= B_FRACTION * abs(d12):
        return "B"
    return "C"


READINGS = {
    "A": "(A) the rounding of SH2's value row is far below its Omega step: SH2's noise model overstates it, and "
         "S_HR(2^3S)'s u is set by its basis step, whose last two values do not fall; a later rule may use M only "
         "with the owner's decision on how S_HR's u is set (NOTES 69h item 2)",
    "B": "(B) the rounding is of the size of the Omega step: SH2's noise model is not shown to overstate it; next, "
         "finer sums (double-double, new code)",
    "C": "(C) undecided: the rounding lies between a tenth and a half of the Omega step",
}


def apply_rule(dbl, lng, sh2_val, sh2_10, sh1_8, sh1_10, q1=None, e4=None):
    """Rule SH3. dbl, lng: {chunk: row} (SH3's double rows, SH2's long-double rows at Omega = 12); sh2_val: SH2's
    value file; sh2_10: SH2's (10, 8, 250) row; sh1_8, sh1_10: SH1's (8, 8, 1500) and (10, 8, 1500) rows.
    Returns (result, lines)."""
    lines, checks = [], {}
    missing = [f"SH3 chunk {c}" for c in CHUNKS if dbl.get(c) is None]
    missing += [f"SH2 chunk {c}" for c in CHUNKS if lng.get(c) is None]
    missing += [n for n, v in (("SH2 value file", sh2_val), ("SH2 (10, 8, 250)", sh2_10),
                               ("SH1 (8, 8, 1500)", sh1_8), ("SH1 (10, 8, 1500)", sh1_10)) if v is None]
    if missing:
        return {"rule": "SH3", "reading": None, "reason": f"missing inputs: {missing}"}, [f"missing inputs: {missing}"]
    if q1 is None:
        q1 = sh1.h3_q1()
    if e4 is None:
        e4 = float(json.loads(sh1.R3_E4.read_text())["values"]["E4"])
    Z = sh1.so.Z

    # (1) the rows
    ok1, why1 = True, []
    for c in CHUNKS:
        d, L = dbl[c], lng[c]
        good = (d.get("omega") == OMEGA and d.get("quadrature_n") == ORDER and d.get("rule") == "log"
                and d.get("chunk") == c and "arithmetic" not in d and d.get("N") == L.get("N")
                and d.get("E") == L.get("E") and L.get("arithmetic") == "longdouble" and L.get("chunk") == c
                and L.get("omega") == OMEGA and L.get("quadrature_n") == ORDER)
        host = d.get("host") or {}
        good = good and bool(host.get("cpu")) and str(host.get("omp_num_threads")) == "1"
        ok1 = ok1 and good
        why1.append(f"chunk {c}: N {d.get('N')}, E {d.get('E')}, host {host.get('cpu')}, threads "
                    f"{host.get('omp_num_threads')}: {'ok' if good else 'NOT the named row'}")
    checks["1_rows"] = ok1
    lines.append("check 1, the rows: " + "; ".join(why1))

    # (2) SH2's per-row checks on the double rows
    ok2, why2 = True, []
    for c in CHUNKS:
        d = dbl[c]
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

    # (3) the integrals over the state alone
    ok3, worst = True, {}
    for c in CHUNKS:
        for k, tol in STATE_TOLERANCES.items():
            diff = abs(float(dbl[c][k]) - float(lng[c][k]))
            worst[k] = max(worst.get(k, 0.0), diff)
            ok3 = ok3 and diff <= tol
    checks["3_state_integrals"] = ok3
    lines.append("check 3, |double - long double| of the integrals over the state (largest over both chunks): "
                 + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))

    # (4) SH2's committed inputs
    st = sh2_val.get("steps", {})
    d12_rows = float(lng[250]["S_HR_transformed"]) - float(sh2_10["S_HR_transformed"])
    up = sh2_val.get("u_parts", {})
    ok4 = (sh2_val.get("rule") == "SH2" and sh2_val.get("all_checks_pass") is True
           and len(sh2_val.get("checks", {})) == 6 and all(sh2_val["checks"].values())
           and sh2_val.get("value_row") == [OMEGA, ORDER, 250] and sh2_val.get("S_HR") == SH2_STATED["value"]
           and up.get("noise") == SH2_STATED["noise"] and up.get("rounding") == SH2_STATED["rounding"]
           and abs(st.get("omega_10_to_12", 0.0) - SH2_D12) <= 5e-9
           and abs(st.get("omega_10_to_12", 0.0) - d12_rows) <= 1e-11)
    checks["4_sh2_inputs"] = ok4
    lines.append(f"check 4, SH2's file: value {sh2_val.get('S_HR')}, noise {up.get('noise')}, rounding "
                 f"{up.get('rounding')}, Omega step {st.get('omega_10_to_12', float('nan')):+.6e} "
                 f"(from its rows {d12_rows:+.6e})")

    # the measurement
    s_long = {c: float(lng[c]["S_HR_transformed"]) for c in CHUNKS}
    delta = {c: float(dbl[c]["S_HR_transformed"]) - s_long[c] for c in CHUNKS}
    big = max(abs(v) for v in delta.values())
    checks["5_small_perturbation"] = big <= LINEAR_GUARD * abs(s_long[250])
    lines.append(f"check 5, largest |double - long double| {big:.3e}, at most {LINEAR_GUARD:.0e} x |value| = "
                 f"{LINEAR_GUARD * abs(s_long[250]):.3e}")
    ok = all(checks.values())
    lines.append("checks: " + ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in checks.items()))

    regroup_long = s_long[150] - s_long[250]          # SH2's rounding term, as its rule forms it
    regroup_double = float(dbl[150]["S_HR_transformed"]) - float(dbl[250]["S_HR_transformed"])
    R = SCALE * big
    M = max(R, abs(regroup_long))
    noise_model = max(lng[250]["noise_changes"])
    d10 = float(sh1_10["S_HR_transformed"]) - float(sh1_8["S_HR_transformed"])
    forms = {}
    for k in FORMS:
        forms[k] = {"double_minus_long_250": float(dbl[250][k]) - float(lng[250][k]),
                    "double_minus_long_150": float(dbl[150][k]) - float(lng[150][k]),
                    "double_150_minus_250": float(dbl[150][k]) - float(dbl[250][k]),
                    "long_150_minus_250": float(lng[150][k]) - float(lng[250][k])}
    reading = classify(M, SH2_D12) if ok else None
    result = {
        "rule": "SH3", "checks": checks, "all_checks_pass": ok, "reading": reading,
        "reading_text": READINGS[reading] if ok else None,
        "delta_double_minus_long": {str(c): delta[c] for c in CHUNKS},
        "R_scaled": R, "M": M, "sh2_rounding_term": abs(regroup_long), "double_regrouping": regroup_double,
        "sh2_noise_model": noise_model, "noise_model_over_M": noise_model / M if M else None,
        "R_over_sh2_rounding": R / abs(regroup_long) if regroup_long else None,
        "D12": SH2_D12, "D12_from_rows": d12_rows, "D10_sh1_double": d10, "M_over_D12": M / abs(SH2_D12),
        "double_noise_draws_1e-12": {str(c): dbl[c]["noise_changes"] for c in CHUNKS},
        "forms": forms,
        "hosts": {str(c): dbl[c].get("host") for c in CHUNKS},
        "seconds": {str(c): dbl[c].get("seconds") for c in CHUNKS},
        "label": "estimates; a measurement of the rounding of SH2's value row, no value of S_HR; rule SH3 applied "
                 "once; not blind",
    }
    lines.append("")
    lines.append("transformed S_HR at Omega = 12, order 8 (double: SH3's rows; long double: SH2's committed rows):")
    for c in CHUNKS:
        lines.append(f"  chunk {c}: double {float(dbl[c]['S_HR_transformed']):.12f}, long double {s_long[c]:.12f}, "
                     f"difference {delta[c]:+.3e}")
    lines.append(f"  regrouping (chunk 150 - 250): double {regroup_double:+.3e}, long double {regroup_long:+.3e}")
    lines.append(f"R = 2^-11 x {big:.3e} = {R:.3e}; M = max(R, |SH2's rounding term|) = {M:.3e}")
    lines.append(f"SH2's noise model (1e-16) {noise_model:.3e} = {noise_model / M:.3g} M" if M else
                 f"SH2's noise model (1e-16) {noise_model:.3e}")
    lines.append(f"D12 = {SH2_D12:+.4e} (SH2), D10 = {d10:+.4e} (SH1's double rows); M = {M / abs(SH2_D12):.2e} |D12|")
    lines.append("every stored form, double - long double at chunk 250 and 150; regrouping in double and in long "
                 "double:")
    for k, v in forms.items():
        lines.append(f"  {k:26s} {v['double_minus_long_250']:+.3e} {v['double_minus_long_150']:+.3e}; "
                     f"{v['double_150_minus_250']:+.3e} {v['long_150_minus_250']:+.3e}")
    lines.append("SH1's noise draws at 1e-12 on the double rows (its model, recorded): "
                 + "; ".join(f"chunk {c}: " + ", ".join(f"{x:.3e}" for x in dbl[c]["noise_changes"]) for c in CHUNKS))
    lines.append("")
    lines.append(f"reading: {READINGS[reading]}" if ok else "rule SH3 gives no reading: a check failed")
    lines.append("No value, u, total or table changes (rule SH3's use clause).")
    return result, lines


def load_inputs(base=HERE):
    dbl = {c: first_row(load_json(row_file(c, base))) for c in CHUNKS}
    lng = {c: first_row(load_json(sh2_row_file(c))) for c in CHUNKS}
    sh2_val = load_json(sh2.VALUE_FILE)
    sh2_10 = first_row(load_json(sh2.ROWS_DIR / "omega10_n8_chunk250.json"))
    sh1_8 = first_row(load_json(sh1.ROWS_DIR / "omega8_n8_chunk1500.json"))
    sh1_10 = first_row(load_json(sh1.ROWS_DIR / "omega10_n8_chunk1500.json"))
    return dbl, lng, sh2_val, sh2_10, sh1_8, sh1_10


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
        raise SystemExit(f"{jf} or {tf} exists: rule SH3 is applied once")
    result, lines = apply_rule(*load_inputs(base))
    jf.write_text(json.dumps(result, indent=1) + "\n")
    text = ["W5 run 61: rule SH3, the rounding of SH2's value row of S_HR(2^3S) by the same row in double precision "
            "(helium/w5/sh3_shr_double12.py); estimates; a measurement, no value; not blind"] + lines
    tf.write_text("\n".join(text) + "\n")
    print("\n".join(text))


if __name__ == "__main__":
    main()
