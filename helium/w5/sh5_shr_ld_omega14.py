#!/usr/bin/env python3
"""Task W5, run 62: rule SH5, a third long-double basis step of S_HR(2^3S): rule SH2's row at Omega = 14, with a
regrouped row beside it (a measurement, no value of S_HR).

    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python helium/w5/sh5_shr_ld_omega14.py row --chunk 250   # then 150
    python helium/w5/sh5_shr_ld_omega14.py reading      # rule SH5 on its rows and SH2's committed rows

Why (NOTES 70j item 3). S_HR(2^3S)'s u in use (rule SQ1: 3.32e-4) is most of the u of the preregistered 2^3S
total. Its two large parts are SH2's noise term (1.90e-4), which rule SH4 measured to be about 2e5 times larger than
the rounding it models, and twice SH2's Omega step (1.41e-4). The transformed sum's steps over Omega = 8 -> 10 -> 12
are -7.57e-5 (SH1's double rows) and -7.04e-5 (SH2's long-double rows): they do not fall, so twice the last step is
not shown to be a safe u (NOTES 70f), and how S_HR's u is set then is the owner's question (70j item 2). A third step,
from Omega = 12 to 14 (N = 658 -> 988), says whether the steps begin to fall. Double precision cannot serve at these
bases (rule SH3: its double rows at Omega = 12 are 4e-3 to 6e-3 off), so the rows are in SH2's long-double code,
unchanged. The rounding of a long-double row grows with the basis (for 2^3P, SP9 to SP11), so a second row at
Omega = 14 with the sums grouped in other chunks measures it there (SH4's method, one sample).

Not blind: SH1's, SH2's, SH3's, SH4's and SQ1's rows and values, the printed S_HR of 2^3S and the per-term table
were known. No row of S_HR(2^3S) at Omega = 14 had been formed before this rule was pushed.

RULE SH5 (written and pushed before either of its rows existed):
  - Rows, fixed now: SH2's long-double row (`sh2_shr_ld.shr_row_ld`, unchanged, its noise draws at 1e-16) at
    (Omega, order, chunk) = (14, 8, 250) and (14, 8, 150), ea_prime.log_rule; one process and one thread each; each
    row once, never rerun; each file records the host (SH3's host record) and the thread setting.
  - Inputs: SH2's committed rows (12, 8, 250) and (10, 8, 250) and its value file; H3's Q1 at Omega = 14
    (helium/checks/h3/results_23S.json); R3's E4 (helium/w2/eq_23S.json); SQ1's value file, for one line of
    arithmetic printed as information (below).
  - Measured: D14 = s(14, 8, 250) - s(12, 8, 250), the step of the transformed S_HR from SH2's value row;
    r = D14 / D12 with D12 = s(12, 8, 250) - s(10, 8, 250) = -7.037e-5 (SH2's committed rows);
    R14 = |s(14, 8, 150) - s(14, 8, 250)|, the regrouping at Omega = 14; the same steps of every stored form, and
    the noise model (SH2's three draws at 1e-16) of the chunk-250 row, as information.
  - Reading, fixed now, only if every check passes:
      (R) R14 >= |D14|/2: the row's rounding is of the step's size, and D14 is not read as a basis step; next, finer
          sums (double-double, new code);
      otherwise, by r:
      (F) 0 < r <= 2/3: the steps fall by at least a third; a geometric tail with ratio r after Omega = 14 is
          |D14| r/(1 - r) <= 2|D14|, so twice the last step would cover it;
      (N) r > 2/3: the steps do not fall by a third (or they grow); twice the last step is not shown to cover the
          tail, for 2^3S as for 2^3P (SP10, SP11);
      (O) r <= 0: the step changes sign (or vanishes); the convergence is not monotonic at these bases.
    No guard on R14 alone: the rounding enters only through (R), so all four readings can occur (NOTES 70h: SH3's
    guard left it one).
  - A forecast written into the rule, not part of it: (N), with D14 between -8e-5 and -5e-5, if D12/D10 = 0.93
    persists (2^3P's D14/D12 was 1.05, SP10); R14 between 1e-9 and 1e-6, from SH4's spread 8.6e-10 at Omega = 12
    and a growth like 2^3P's.
  - Checks; if one fails, no reading:
      (1) each row is the named row: Omega 14, order 8, rule log, its chunk, long double with noise size 1e-16,
          N = 988, the two rows' E equal, a host record with one thread;
      (2) SH2's per-row checks on each new row: <H_R'>/(2 Z Q1) - 1 within 1e-6 (H3's Q1 at Omega = 14),
          |<H_R> - E4| <= 1e-4, |<psi|g>| < 1e-6, Cauchy-Schwarz ratios in (0, 1] (plain and transformed forms);
      (3) the integrals over the state alone agree between the two new rows (SH4's tolerances): H_R, H_R_prime,
          H_R_prime_direct, Q_mean, Q_f, Q_fprime, Q_g within 1e-10; norm_ratio and psi_g within 1e-13;
          psi_g_direct within 1e-15;
      (4) SH2's committed inputs as stated (SH4's check 4): its value file (rule SH2, six checks passing, value row
          (12, 8, 250), value, noise and rounding terms as stated) and D12 from its rows;
      (5) SH2's check 5 one step on: the plain diagonal sums <f|G'|f> and <f'|G'|f'> fall from Omega = 12 to 14;
      (6) the energy falls: E at Omega = 14 below E of SH2's value row (the bases are nested).
  - Information, not a reading and not a value: s(14, 8, 250) plus SQ1's order correction for 2^3S (8.302e-5),
    and its difference from SQ1's S_HR(2^3S) in use.
  - Use: SH5 changes no value, u, total or table; SQ1's S_HR(2^3S) and its u stay in use. A later rule may use SH5's
    rows (a value at Omega = 14, or its steps in a u) only together with the owner's decision on how S_HR's u is set
    when the basis steps do not fall (NOTES 70j item 2).
A rule that gives no reading is not changed afterwards.
Everything here is an **estimate**.
"""

import argparse
import decimal
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sh1_shr as sh1  # noqa: E402
import sh2_shr_ld as sh2  # noqa: E402
import sh3_shr_double12 as sh3  # noqa: E402

OMEGA, ORDER = 14, 8
N_EXPECTED = 988
CHUNKS = (250, 150)
VALUE_CHUNK = 250
ROWS_SUBDIR = "sh5_rows"
READING_NAME = "sh5_reading.json"
OUTPUT_NAME = "sh5_reading_output.txt"
R_FRACTION = 0.5
F_RATIO = 2.0 / 3.0
STATE_TOLERANCES = {"H_R": 1e-10, "H_R_prime": 1e-10, "H_R_prime_direct": 1e-10, "Q_mean": 1e-10, "Q_f": 1e-10,
                    "Q_fprime": 1e-10, "Q_g": 1e-10, "norm_ratio": 1e-13, "psi_g": 1e-13, "psi_g_direct": 1e-15}
FORMS = sh3.FORMS
SQ1_VALUE_FILE = HERE / "sq1_value.json"


def row_file(chunk, base=HERE):
    return pathlib.Path(base) / ROWS_SUBDIR / f"omega{OMEGA}_n{ORDER}_chunk{chunk}.json"


def run_row(chunk, base=HERE, log=print):
    if chunk not in CHUNKS:
        raise SystemExit(f"rule SH5's rows have chunk {CHUNKS[0]} or {CHUNKS[1]}, not {chunk}")
    f = row_file(chunk, base)
    if f.exists():
        raise SystemExit(f"{f} exists: rule SH5's rows are never rerun")
    f.parent.mkdir(parents=True, exist_ok=True)
    host = sh3.host_record()
    row = sh2.shr_row_ld(OMEGA, n=ORDER, chunk=chunk, rule="log", log=log)
    row["host"] = host
    f.write_text(json.dumps({"label": "helium 2^3S: S_HR = <H_R' psi|G'|H_R psi>, rule SH2's long-double code at "
                                      "Omega = 14; estimates, rule SH5's rows (helium/w5/sh5_shr_ld_omega14.py)",
                             "rows": [row]}, indent=1) + "\n")
    return f


def classify(d14, d12, r14):
    if r14 >= R_FRACTION * abs(d14):
        return "R"
    r = d14 / d12
    if r <= 0:
        return "O"
    if r <= F_RATIO:
        return "F"
    return "N"


READINGS = {
    "R": "(R) the row's rounding is of the step's size: D14 is not read as a basis step; next, finer sums "
         "(double-double, new code)",
    "F": "(F) the steps fall by at least a third: a geometric tail with ratio r after Omega = 14 is at most 2|D14|, so "
         "twice the last step would cover it; a later rule may use this only with the owner's decision on how S_HR's "
         "u is set (NOTES 70j item 2)",
    "N": "(N) the steps do not fall by a third: twice the last step is not shown to cover the tail, for 2^3S as for "
         "2^3P; the owner's question on how S_HR's u is set (NOTES 70j item 2) stands for both states",
    "O": "(O) the step changes sign: the convergence is not monotonic at these bases; the owner's question on how "
         "S_HR's u is set (NOTES 70j item 2) stands",
}


def apply_rule(new, ref, sh2_val, sh2_10, sq1_val, q1=None, e4=None):
    """Rule SH5. new: {250: row, 150: row} (SH5's rows); ref: SH2's committed (12, 8, 250) row; sh2_val: SH2's value
    file; sh2_10: SH2's (10, 8, 250) row; sq1_val: SQ1's value file. Returns (result, lines)."""
    lines, checks = [], {}
    missing = [f"SH5 chunk {c}" for c in CHUNKS if new.get(c) is None]
    missing += [n for n, v in (("SH2 (12, 8, 250)", ref), ("SH2 value file", sh2_val), ("SH2 (10, 8, 250)", sh2_10),
                               ("SQ1 value file", sq1_val)) if v is None]
    if missing:
        return {"rule": "SH5", "reading": None, "reason": f"missing inputs: {missing}"}, [f"missing inputs: {missing}"]
    if q1 is None:
        q1 = sh1.h3_q1()
    if e4 is None:
        e4 = float(json.loads(sh1.R3_E4.read_text())["values"]["E4"])
    Z = sh1.so.Z
    e_new = new[CHUNKS[0]].get("E")

    ok1, why1 = True, []
    for c in CHUNKS:
        d = new[c]
        host = d.get("host") or {}
        good = (d.get("omega") == OMEGA and d.get("quadrature_n") == ORDER and d.get("rule") == "log"
                and d.get("chunk") == c and d.get("arithmetic") == "longdouble" and d.get("noise_eps") == 1e-16
                and d.get("N") == N_EXPECTED and d.get("E") == e_new and e_new is not None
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
    for k, tol in STATE_TOLERANCES.items():
        diff = abs(float(new[CHUNKS[1]][k]) - float(new[CHUNKS[0]][k]))
        worst[k] = diff
        ok3 = ok3 and diff <= tol
    checks["3_state_integrals"] = ok3
    lines.append("check 3, |chunk 150 - chunk 250| of the integrals over the state: "
                 + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))

    st = sh2_val.get("steps", {})
    up = sh2_val.get("u_parts", {})
    d12 = float(ref["S_HR_transformed"]) - float(sh2_10["S_HR_transformed"])
    ok4 = (sh2_val.get("rule") == "SH2" and sh2_val.get("all_checks_pass") is True
           and len(sh2_val.get("checks", {})) == 6 and all(sh2_val["checks"].values())
           and sh2_val.get("value_row") == [12, ORDER, VALUE_CHUNK] and sh2_val.get("S_HR") == sh3.SH2_STATED["value"]
           and up.get("noise") == sh3.SH2_STATED["noise"] and up.get("rounding") == sh3.SH2_STATED["rounding"]
           and ref.get("omega") == 12 and ref.get("chunk") == VALUE_CHUNK and sh2_10.get("omega") == 10
           and abs(st.get("omega_10_to_12", 0.0) - sh3.SH2_D12) <= 5e-9
           and abs(st.get("omega_10_to_12", 0.0) - d12) <= 1e-11)
    checks["4_sh2_inputs"] = ok4
    lines.append(f"check 4, SH2's file: value {sh2_val.get('S_HR')}, noise {up.get('noise')}, rounding "
                 f"{up.get('rounding')}, Omega step {st.get('omega_10_to_12', float('nan')):+.6e} "
                 f"(from its rows {d12:+.6e})")

    v14 = new[VALUE_CHUNK]
    ok5 = all(float(v14[q]) < float(ref[q]) for q in ("EA_prime_plain", "plain_primeprime"))
    checks["5_plain_falls"] = ok5
    lines.append("check 5, plain <f|G'|f>, <f'|G'|f'> at Omega 12 and 14: "
                 + "; ".join(f"{float(d['EA_prime_plain']):.9f}, {float(d['plain_primeprime']):.9f}" for d in (ref, v14)))

    try:
        ok6 = decimal.Decimal(str(e_new)) < decimal.Decimal(str(ref.get("E")))
    except decimal.InvalidOperation:
        ok6 = False
    checks["6_energy_falls"] = ok6
    lines.append(f"check 6, E at Omega 12 and 14: {ref.get('E')}, {e_new}")
    ok = all(checks.values())
    lines.append("checks: " + ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in checks.items()))

    s12 = float(ref["S_HR_transformed"])
    s14 = {c: float(new[c]["S_HR_transformed"]) for c in CHUNKS}
    d14 = s14[VALUE_CHUNK] - s12
    r14 = abs(s14[CHUNKS[1]] - s14[VALUE_CHUNK])
    r = d14 / d12
    noise_model = max(v14["noise_changes"])
    forms = {}
    for k in FORMS:
        a12, a14 = float(ref[k]), float(v14[k])
        forms[k] = {"step_12_to_14": a14 - a12, "step_10_to_12": float(ref[k]) - float(sh2_10[k]),
                    "regrouping_150_minus_250": float(new[CHUNKS[1]][k]) - a14}
    sq1 = (sq1_val.get("states") or {}).get("2^3S") or {}
    corr = sq1.get("correction")
    info = None
    if sq1_val.get("rule") == "SQ1" and sq1.get("value_rule") == "SH2" and corr is not None and sq1.get("value") is not None:
        cand = s14[VALUE_CHUNK] + float(corr)
        info = {"s14_plus_SQ1_correction": cand, "minus_SQ1_S_HR": cand - float(sq1["value"]),
                "SQ1_correction": float(corr), "SQ1_S_HR": sq1["value"], "SQ1_u": sq1.get("u")}
    reading = classify(d14, d12, r14) if ok else None
    result = {
        "rule": "SH5", "checks": checks, "all_checks_pass": ok, "reading": reading,
        "reading_text": READINGS[reading] if ok else None,
        "S_HR_long_double": {"12 (SH2, chunk 250)": ref["S_HR_transformed"],
                             **{f"14 (chunk {c})": new[c]["S_HR_transformed"] for c in CHUNKS}},
        "D12": d12, "D14": d14, "r": r, "R14": r14, "R14_over_D14": r14 / abs(d14) if d14 else None,
        "noise_model_omega14": noise_model, "noise_draws_1e-16": {str(c): new[c]["noise_changes"] for c in CHUNKS},
        "forms": forms, "E": {"12": ref.get("E"), "14": e_new},
        "information_not_a_value": info,
        "hosts": {str(c): new[c].get("host") for c in CHUNKS},
        "seconds": {str(c): new[c].get("seconds") for c in CHUNKS},
        "label": "estimates; a third basis step of S_HR(2^3S) and its rounding, no value of S_HR; rule SH5 applied "
                 "once; not blind",
    }
    lines.append("")
    lines.append("transformed S_HR, order 8, long double (Omega = 10 and 12: SH2's committed rows, chunk 250; "
                 "Omega = 14: SH5's rows):")
    lines.append(f"  Omega 10: {sh2_10['S_HR_transformed']}")
    lines.append(f"  Omega 12: {ref['S_HR_transformed']}")
    for c in CHUNKS:
        lines.append(f"  Omega 14, chunk {c}: {new[c]['S_HR_transformed']}")
    lines.append(f"D12 = {d12:+.4e}; D14 = {d14:+.4e}; r = D14/D12 = {r:.4f}")
    lines.append(f"R14 = |chunk 150 - chunk 250| at Omega 14 = {r14:.3e}"
                 + (f" = {r14 / abs(d14):.2e} |D14|" if d14 else ""))
    lines.append(f"noise model of the chunk-250 row (SH2's three draws at 1e-16, information): "
                 + ", ".join(f"{x:.4e}" for x in v14["noise_changes"]))
    lines.append("every stored form: step 10 -> 12, step 12 -> 14, regrouping at 14 (150 - 250):")
    for k, v in forms.items():
        lines.append(f"  {k:26s} {v['step_10_to_12']:+.4e} {v['step_12_to_14']:+.4e} {v['regrouping_150_minus_250']:+.3e}")
    if info is not None:
        lines.append(f"information, not a value: s(14, 8, 250) + SQ1's order correction ({info['SQ1_correction']:+.6e})"
                     f" = {info['s14_plus_SQ1_correction']:.9f}; minus SQ1's S_HR(2^3S) {info['SQ1_S_HR']:.9f} (u "
                     f"{info['SQ1_u']:.3e}): {info['minus_SQ1_S_HR']:+.3e}")
    lines.append("")
    lines.append(f"reading: {READINGS[reading]}" if ok else "rule SH5 gives no reading: a check failed")
    lines.append("No value, u, total or table changes (rule SH5's use clause).")
    return result, lines


def load_inputs(base=HERE):
    new = {c: sh3.first_row(sh3.load_json(row_file(c, base))) for c in CHUNKS}
    ref = sh3.first_row(sh3.load_json(sh3.sh2_row_file(VALUE_CHUNK)))
    sh2_val = sh3.load_json(sh2.VALUE_FILE)
    sh2_10 = sh3.first_row(sh3.load_json(sh2.ROWS_DIR / "omega10_n8_chunk250.json"))
    sq1_val = sh3.load_json(SQ1_VALUE_FILE)
    return new, ref, sh2_val, sh2_10, sq1_val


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
        raise SystemExit(f"{jf} or {tf} exists: rule SH5 is applied once")
    result, lines = apply_rule(*load_inputs(base))
    jf.write_text(json.dumps(result, indent=1) + "\n")
    text = ["W5 run 62: rule SH5, a third long-double basis step of S_HR(2^3S) at Omega = 14 and its regrouping "
            "(helium/w5/sh5_shr_ld_omega14.py); estimates; a measurement, no value; not blind"] + lines
    tf.write_text("\n".join(text) + "\n")
    print("\n".join(text))


if __name__ == "__main__":
    main()
