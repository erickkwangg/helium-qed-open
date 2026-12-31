#!/usr/bin/env python3
"""Task W5, run 59: rule SP11: rule SP10's Omega = 14 row of S_HR(2^3P) again, with only the chunk size changed
(1000 instead of 1500), which measures the rounding of that row instead of modelling it (estimates; a measurement,
no value of S_HR).

    OMP_NUM_THREADS=1 python helium/w5/sp11_shr_p_chunk14.py part --part 0 --of 6   # one part of the row (14, 8, 1000)
    OMP_NUM_THREADS=1 python helium/w5/sp11_shr_p_chunk14.py combine               # the row from its six parts
    python helium/w5/sp11_shr_p_chunk14.py reading                                  # rule SP11 on the two rows

Why (NOTES 67c, 67d, 67h item 3). Rule SP10's row (14, 8, 1500) gave no value: its third basis step D14 = s_14 -
s_12 = -4.272e-5 is 1.05 times D12 = -4.070e-5, with the same sign, so its check 7 (the steps fall) fails. Its
reading, fixed before its row, is "rounding-limited": its noise model (each component of the two right-hand sides Af
and Bf multiplied by 1 + 1e-16 x a standard normal, in long double) is 0.126 there, 5,070 times Omega = 12's, and
scaled to the rounding rule SP9 measured at Omega = 12 it is 1.02e-3, 48 times |D14| / 2. By that reading the next
step is to measure the rounding at Omega = 14 with a regrouped row (SP10's docstring). At Omega = 12 the same scaled
model was 7.3 times the change SP9 measured (2.01e-7 against 2.75e-8), so it may overstate the rounding here too;
that D14 came out within 5 % of D12 points the same way. Only a measurement can say.

What the chunk size does: as SP9's docstring says (sp6_shr_p_ld.vectors_free_ld and apply_coefficients, unchanged).
The quadrature's points are taken in chunks of `chunk` consecutive points; each chunk's sum of every basis vector is
one long-double matrix product per factor, added term after term, and the chunk sums are added to the running totals
one after another; the six parts are added in the order 0, ..., 5. Chunk 1000 instead of 1500 regroups every one of
these sums and so changes their rounding. It changes no point, weight, basis function or exponent. One more thing
can differ here, unlike SP9: SP10's parts ran on an AMD EPYC 7763 (their host records), and SP11's parts may run on
another CPU (this run's runner is an Intel Xeon 6975P-C). The state's double-precision fields go through numpy's
and OpenBLAS's CPU-dependent kernels (OpenBLAS selects its 'SkylakeX' kernels on this runner; numpy's loops use
AVX-512 where the CPU has it), so they may differ in their last bits between the two CPUs. That is a rounding of the
row too. So Delta samples the difference of two roundings that differ in the grouping of the sums and perhaps in
the per-point double-precision fields; it does not separate the two. Each part records its host, the OpenBLAS
kernel and numpy's CPU features.

RULE SP11 (written and pushed before any part of its row existed; PREREGISTRATION.md section 2, in the form of SP9
and SP10):
  - Production row, fixed now: (Omega, quadrature order, chunk) = (14, 8, 1000), N = 1360: SP10's row with only the
    chunk size changed. SP6's code unchanged: sp6_shr_p_ld.run_part over K = 6 parts of the chunks
    (sp4_shr_p.chunk_starts: 2,181 chunks, 363 or 364 per part), one process and one thread each, stored as SP6's
    parts are, with SP10's host record plus the OpenBLAS kernel and numpy's CPU features. At most three parts at once
    (about 4.5 GB each), in waves that may fall in different runs. The part command refuses to rerun a part that
    exists; a part that fails before its file is written is rerun from scratch with the same arguments, and the
    journal says so. `combine` is sp6_shr_p_ld.combine with noise_ld=True (SP7's noise factor: three draws at 1e-16,
    the same seed as SP8's and SP10's). No second pass. Nothing else counts as a row of SP11.
  - Measured: Delta = s(1000) - s(1500), the "both" value of this row minus that of SP10's committed row
    (sp10_rows/omega14_n8_chunk1500.json); and, from the two rows' committed parts summed by
    sp6_shr_p_ld.add_parts, the relative change of every component of Af and Bf (sp9_shr_p_chunk.component_rounding,
    unchanged): its root mean square rho_A, rho_B and its largest value.
  - Reading, fixed now (it gives no value of S_HR, and changes no rule, total or table). With R = |Delta| and
    D14 = -4.272e-5 as stored in SP10's value file:
      (A) R <= |D14| / 10: the row's rounding does not explain D14, so D14 is a basis step, and the "both" form's
          steps over Omega = 8 to 14 (+1.9e-5, -4.1e-5, -4.3e-5) do not fall. Next: a u for S_HR(2^3P) that does
          not rest on falling steps, which is the owner's judgment (NOTES 67h item 4), before any rule takes a value
          from the Omega = 14 row; a larger basis would need sums finer than long double (NOTES 67d).
      (B) R >= |D14| / 2: the row's rounding is of D14's size, so long-double rows at Omega = 14 cannot set a basis
          step at this level, and D14 says nothing about the convergence. Next: finer sums (double-double; new code,
          likely a needs-spark task).
      (C) otherwise: undecided; both of the above.
    R is a single sample of a difference of two roundings, so (A) on its own is not proof (SP9's docstring: for two
    independent Gaussian errors of equal size, |Delta| falls below a tenth of its typical size about 8 % of the
    time). Printed with it, not part of the reading: SP10's rounding term (its bare model x SP9's rho / (sqrt(2) x
    1e-16)) and its ratio to R; and the model scaled to this row's own components, SP10's bare model x
    max(rho_A, rho_B) / (sqrt(2) x 1e-16), the line SP9 printed one basis down.
  - Checks; if one fails, the rule gives no reading:
    (1) the row is made of exactly the parts 0, ..., 5 of 6, which cover each of its chunks once (sp4.parts_check),
        in long double with a 64-bit mantissa; it is (14, 8, 1000) with N = 1360 and SP7's noise factor; it has the
        N and the energy (22 digits) of SP10's row; every part records its host;
    (2) the quadrature reproduces the state's exact norm, |<psi|psi>_quadrature / s - 1| <= 1e-6;
    (3) the row gives SP10's <H_R> and <H_R'> to 1e-9 relative (SP6's tolerance): the same state on the same points;
    (4) check C3 <= 1e-3 and each of the three parts of check C4 <= 1e-5 in absolute value (SP4's);
    (5) SP10's value file is SP10's committed result: rule SP10, no value, every one of its nine checks passing
        except (7), reading "rounding-limited", its s_14 the "both" value of SP10's row, its s_12 the "both" value of
        SP8's row, and its D14 = s_14 - s_12;
    (6) the component comparison covers all 1360 components of Af and Bf, each of SP10's components nonzero, and
        both sets of parts are long double with a 64-bit mantissa (SP10's parts as committed).
  - Also printed: Delta for every form, the noise changes of both rows (the same draws on rows that differ only by
    rounding), check D2 (as trial_row forms it) and the orthogonality figure of both rows, the number of components
    of the 13 basis vectors that differ, and the CPUs of both rows' parts.
SP10, SP9, SP8, SP7 and S14 stand as applied; SP11 changes none of them, and nothing here changes a total or the
per-term table. A rule that gives no reading is not changed afterwards; a new rule would say what it knew.

Not blind, and it cannot be: SP10's row, value and output, SP8's, SP9's and SP7's rows and values, and the printed
value were known. Nothing of a row at Omega = 14 with chunk 1000 had been formed before the push. A forecast written
before the row (not a rule): if the scaled model overstates the rounding by as much as at Omega = 12 (7.3 times), R
would be about 1.4e-4, reading (B); if the rounding is as small against the step as at Omega = 12 (1/1,500 of D12),
R would be about 3e-8, reading (A). The model favours (B); that D14 came out within 5 % of D12 favours (A).
Everything here is an **estimate** (quadrature; convergence with the basis; rounding sampled once).
"""

import argparse
import ctypes
import glob
import json
import math
import os
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sp4_shr_p as sp4  # noqa: E402
import sp6_shr_p_ld as sp6  # noqa: E402
import sp8_shr_p_omega12 as sp8  # noqa: E402
import sp9_shr_p_chunk as sp9  # noqa: E402
import sp10_shr_p_omega14 as sp10  # noqa: E402

ROW = (14, 8, 1000)
SP10_ROW = sp10.ROW                          # (14, 8, 1500)
SP8_ROW = sp8.ROW                            # (12, 8, 1500)
N_ROW = sp10.N_ROW                           # 1360
K_PARTS = sp10.K_PARTS                       # 6
ROWS_DIR = HERE / "sp11_rows"
PARTS_DIR = ROWS_DIR / "parts"
READING_FILE = HERE / "sp11_reading.json"
OUTPUT_FILE = HERE / "sp11_reading_output.txt"
SP10_ROWS = sp10.ROWS_DIR
SP10_PARTS = sp10.PARTS_DIR
SP10_VALUE_FILE = sp10.VALUE_FILE
SP8_ROWS = sp8.ROWS_DIR
A_FRACTION, B_FRACTION = sp9.A_FRACTION, sp9.B_FRACTION      # 0.1 and 0.5 of |D14|
MODEL_EPS = sp6.NOISE_EPS_LD                 # 1e-16, the model's per-component size
TOL_NORM, TOL_H, TOL_C3, TOL_C4 = sp6.TOL_NORM, sp6.TOL_H, sp6.TOL_C3, sp6.TOL_C4
SP10_CHECKS = ("1_parts", "2_norm", "3_second_pass_and_energy", "4_c3_c4", "5_d2_exact_ortho", "7_steps_fall",
               "8_sq1", "9_earlier_rules", "6_noise_asymmetry")
FORMS, OTHER_FORMS = sp6.FORMS, sp6.OTHER_FORMS


def part_file(part, of=K_PARTS, d=PARTS_DIR):
    return sp6.part_file(*ROW, part, of, d)


def row_file(d=ROWS_DIR):
    return sp6.row_file(*ROW, d=d)


def load_json(f):
    f = pathlib.Path(f)
    return json.loads(f.read_text()) if f.exists() else None


def blas_kernel():
    """The kernel set numpy's OpenBLAS selected on this CPU (recorded, not used); None if it cannot be read."""
    try:
        libs = sorted(glob.glob(os.path.join(os.path.dirname(np.__file__), "..", "numpy.libs", "*openblas*")))
        for lib in libs:
            so = ctypes.CDLL(lib)
            for name in ("scipy_openblas_get_corename64_", "scipy_openblas_get_corename", "openblas_get_corename64_",
                         "openblas_get_corename"):
                f = getattr(so, name, None)
                if f is not None:
                    f.restype = ctypes.c_char_p
                    return f().decode()
    except (OSError, AttributeError, UnicodeDecodeError):
        pass
    return None


def numpy_cpu_features():
    """numpy's CPU features found at run time (recorded, not used); None if they cannot be read."""
    try:
        from numpy._core._multiarray_umath import __cpu_features__ as feats
        return sorted(k for k, v in feats.items() if v)
    except ImportError:
        return None


def host_info():
    h = sp10.host_info()
    h["openblas_kernel"] = blas_kernel()
    h["numpy_cpu_features"] = numpy_cpu_features()
    h["openblas_coretype_env"] = os.environ.get("OPENBLAS_CORETYPE")
    return h


def load_hosts(of=K_PARTS, parts_dir=PARTS_DIR, row=None):
    files = [sp6.part_file(*(ROW if row is None else row), k, of, parts_dir) for k in range(of)]
    if not all(f.exists() for f in files):
        return None
    return [json.loads(f.read_text()).get("host") for f in files]


def classify(R, d14):
    if R <= A_FRACTION * abs(d14):
        return "A"
    if R >= B_FRACTION * abs(d14):
        return "B"
    return "C"


READINGS = {
    "A": "(A) the row's rounding does not explain D14: D14 is a basis step, and the 'both' form's steps over Omega = 8 "
         "to 14 do not fall; next, a u for S_HR(2^3P) that does not rest on falling steps (the owner's judgment, "
         "NOTES 67h item 4) before any rule takes a value from the Omega = 14 row",
    "B": "(B) the row's rounding is of D14's size: long-double rows at Omega = 14 cannot set a basis step at this "
         "level, and D14 says nothing about the convergence; next, finer sums (double-double, new code)",
    "C": "(C) undecided: both of the above",
}


def apply_rule(row, sp10_row, sp10_val, sp8_row, comp, hosts=None):
    """Rule SP11 on its row, SP10's committed row and value file, SP8's committed row, the component comparison of
    the two Omega = 14 rows' parts and the host records of SP11's six parts. Returns a dict with the checks, and the
    measurement and the reading if every check passes."""
    checks, notes = {}, []
    if row is None or sp10_row is None or sp10_val is None or sp8_row is None or comp is None:
        return {"reading": None, "checks": {"inputs_present": False},
                "notes": ["missing SP11's row or parts, or SP10's row, parts or value file, or SP8's row"]}
    pp = row.get("sp6_parts", {})
    hosts_ok = hosts is not None and len(hosts) == K_PARTS and all(isinstance(h, dict) and h for h in hosts)
    checks["1_parts"] = bool(pp.get("of") == K_PARTS and str(pp.get("check", "")).startswith("parts 0..")
                             and pp.get("E_parts") == row["E"] and pp.get("N_parts") == row["N"]
                             and row.get("arithmetic") == "longdouble" and row.get("noise_ld") is True
                             and (row["omega"], row["quadrature_n"], row["chunk"]) == ROW and row["N"] == N_ROW
                             and row["N"] == sp10_row["N"] and row["E"] == sp10_row["E"] and hosts_ok)
    checks["2_norm"] = bool(abs(row["norm_ratio"] - 1) <= TOL_NORM)
    c3 = True
    for k in ("H_R", "H_R_prime"):
        rel = (float(row[k]) - float(sp10_row[k])) / abs(float(sp10_row[k]))
        notes.append("check 3: <%s> minus SP10's, relative %+.2e (at most %.0e)" % (k, rel, TOL_H))
        c3 = c3 and abs(rel) <= TOL_H
    checks["3_same_state_and_points"] = bool(c3)
    checks["4_c3_c4"] = bool(row["checkC3_rel"] <= TOL_C3 and abs(row["checkC4_gPq_rel"]) <= TOL_C4
                             and abs(row["checkC4_gPU_rel"]) <= TOL_C4 and abs(row["checkC4_lap_rel"]) <= TOL_C4)
    sc = sp10_val.get("checks", {})
    s14_old = sp10_row["forms"]["both"]["value"]
    s12 = sp8_row["forms"]["both"]["value"]
    have = all(isinstance(sp10_val.get(k), float) for k in ("s_14", "s_12", "D14"))
    checks["5_sp10"] = bool(have and sp10_val.get("rule") == "SP10" and sp10_val.get("value") is None
                            and set(sc) == set(SP10_CHECKS) and sc.get("7_steps_fall") is False
                            and all(v for k, v in sc.items() if k != "7_steps_fall")
                            and sp10_val.get("reading") == "rounding-limited"
                            and sp10_val["s_14"] == s14_old and sp10_val["s_12"] == s12
                            and sp10_val["D14"] == sp10_val["s_14"] - sp10_val["s_12"]
                            and (sp10_row["omega"], sp10_row["quadrature_n"], sp10_row["chunk"]) == SP10_ROW
                            and (sp8_row["omega"], sp8_row["quadrature_n"], sp8_row["chunk"]) == SP8_ROW)
    checks["6_components"] = bool(all(comp.get(k, {}).get("n") == N_ROW and comp[k].get("nonzero") is True
                                      for k in ("Af", "Bf"))
                                  and comp.get("mantissa_bits") == [64] and comp.get("arithmetic") == ["longdouble"])
    s_new = row["forms"]["both"]["value"]
    delta = s_new - s14_old
    out = {"checks": checks, "notes": notes, "s_new": s_new, "s_sp10": s14_old, "delta": delta}
    if not all(checks.values()):
        out["reading"] = None
        return out
    d14 = sp10_val["D14"]
    R = abs(delta)
    rho = max(comp["Af"]["rms_rel"], comp["Bf"]["rms_rel"])
    bare = max(abs(x) for x in sp10_row["noise_changes_both"])
    sp10_term = sp10_val["u_parts"]["rounding_14"]
    out.update({"R": R, "D14": d14, "R_over_D14": R / abs(d14), "line_A": A_FRACTION * abs(d14),
                "line_B": B_FRACTION * abs(d14), "sp10_bare_model": bare, "sp10_rounding_term": sp10_term,
                "sp10_term_over_R": sp10_term / R if R > 0 else math.inf, "rho": rho,
                "model_scaled": bare * rho / (math.sqrt(2) * MODEL_EPS)})
    out["reading"] = classify(R, d14)
    return out


def cpus(hosts):
    if not hosts:
        return "no host records"
    return ", ".join(sorted({str((h or {}).get("cpu")) for h in hosts}))


def reading(rows_dir=ROWS_DIR, sp10_rows=SP10_ROWS, sp10_parts=SP10_PARTS, sp10_value_file=SP10_VALUE_FILE,
            sp8_rows=SP8_ROWS, write=True, reading_file=READING_FILE, output_file=OUTPUT_FILE):
    rows_dir = pathlib.Path(rows_dir)
    row = load_json(row_file(rows_dir))
    sp10_row = load_json(sp6.row_file(*SP10_ROW, d=sp10_rows))
    sp10_val = load_json(sp10_value_file)
    sp8_row = load_json(sp6.row_file(*SP8_ROW, d=sp8_rows))
    parts_new = sp9.load_parts(ROW, K_PARTS, rows_dir / "parts")
    parts_old = sp9.load_parts(SP10_ROW, K_PARTS, sp10_parts)
    comp = sp9.component_rounding(parts_new, parts_old) if parts_new and parts_old else None
    hosts = load_hosts(K_PARTS, rows_dir / "parts")
    hosts_old = load_hosts(K_PARTS, sp10_parts, row=SP10_ROW)
    res = apply_rule(row, sp10_row, sp10_val, sp8_row, comp, hosts=hosts)
    res["rule"] = "SP11"
    res["components"] = comp
    res["cpus"] = {"SP11": cpus(hosts), "SP10": cpus(hosts_old)}
    lines = ["W5 run 59: rule SP11 (helium/w5/sp11_shr_p_chunk14.py): SP10's Omega = 14 row of S_HR(2^3P) with the "
             "chunk size 1000 instead of 1500, which measures the rounding of that row; estimates; a measurement, no "
             "value of S_HR; no printed number here", ""]
    if "inputs_present" in res["checks"]:
        lines += res["notes"]
    else:
        lines.append("forms: chunk 1000 (this row), chunk 1500 (SP10's row), difference")
        for f in FORMS:
            a_, b_ = row["forms"][f]["value"], sp10_row["forms"][f]["value"]
            lines.append(f"  {f:<14s} {a_:.12f}  {b_:.12f}  {a_ - b_:+.3e}")
        for f in OTHER_FORMS:
            a_, b_ = float(row[f]), float(sp10_row[f])
            lines.append(f"  {f:<14s} {a_:.12f}  {b_:.12f}  {a_ - b_:+.3e}")
        lines += ["", f"checks of the row: norm - 1 {row['norm_ratio'] - 1:+.1e}, C3 {row['checkC3_rel']:.1e}, C4 "
                  f"{row['checkC4_gPq_rel']:+.1e} {row['checkC4_gPU_rel']:+.1e} {row['checkC4_lap_rel']:+.1e}",
                  "noise changes (both, at 1e-16, the factor in long double): this row ["
                  + ", ".join(f"{x:+.3e}" for x in row["noise_changes_both"]) + "], SP10's ["
                  + ", ".join(f"{x:+.3e}" for x in sp10_row["noise_changes_both"]) + "]",
                  f"recorded: D2 as trial_row forms it {row['checkD2_dev'] / row['checkD2_scale']:+.2e} of its scale "
                  f"(SP10's {sp10_row['checkD2_dev'] / sp10_row['checkD2_scale']:+.2e}); largest |x^T S c_j / s| "
                  f"{row['ortho_check']:.2e} (SP10's {sp10_row['ortho_check']:.2e})",
                  f"parts {row['sp6_parts']['seconds_parts']} s; combine {row.get('seconds')} s",
                  f"CPUs of the parts: this row {res['cpus']['SP11']}; SP10's {res['cpus']['SP10']}"]
        c = res["components"]
        if c.get("size_mismatch"):
            lines.append("components: the two rows' vectors differ in size")
        else:
            lines.append("components, relative change from SP10's parts: Af rms %.2e max %.2e (%d of %d differ); Bf "
                         "rms %.2e max %.2e (%d of %d differ); the 13 basis vectors: %d of %d components differ"
                         % (c["Af"]["rms_rel"], c["Af"]["max_rel"], c["Af"]["n_differ"], c["Af"]["n"],
                            c["Bf"]["rms_rel"], c["Bf"]["max_rel"], c["Bf"]["n_differ"], c["Bf"]["n"],
                            c["basis_vectors"]["n_differ"], c["basis_vectors"]["n"]))
        lines += [""] + res["notes"] + [""]
        lines.append("checks: " + ", ".join(f"{k} {'pass' if ok else 'FAIL'}" for k, ok in res["checks"].items()))
        lines.append("")
        if res["reading"] is None:
            lines.append("no reading (a check failed; rule SP11 gives no reading and is not changed)")
        else:
            lines.append(f"Delta = s(1000) - s(1500) = {res['delta']:+.3e}; R = |Delta| = {res['R']:.3e}")
            lines.append(f"  against D14 = {res['D14']:+.3e}: R/|D14| = {res['R_over_D14']:.3e} (lines: A at "
                         f"{res['line_A']:.3e}, B at {res['line_B']:.3e})")
            lines.append(f"  printed, not part of the reading: SP10's rounding term {res['sp10_rounding_term']:.3e} = "
                         f"{res['sp10_term_over_R']:.3e} x R; the model scaled to this row's components, "
                         f"{res['sp10_bare_model']:.3e} x {res['rho']:.2e} / (sqrt 2 x 1e-16) = "
                         f"{res['model_scaled']:.3e}")
            lines.append("reading: " + READINGS[res["reading"]])
    if write:
        pathlib.Path(reading_file).write_text(json.dumps(res, indent=1, default=str) + "\n")
        pathlib.Path(output_file).write_text("\n".join(lines) + "\n")
    return res, lines


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=("part", "combine", "reading"))
    ap.add_argument("--part", type=int)
    ap.add_argument("--of", type=int, default=K_PARTS)
    ap.add_argument("--outdir", help="rows folder (default sp11_rows/); parts go to its parts/ subfolder; with "
                                     "reading, the reading files go there too")
    a = ap.parse_args()
    omega, n, chunk = ROW
    rows_dir = ROWS_DIR if a.outdir is None else pathlib.Path(a.outdir)
    parts_dir = rows_dir / "parts"
    if a.what == "reading":
        files = {} if a.outdir is None else {"reading_file": rows_dir / READING_FILE.name,
                                             "output_file": rows_dir / OUTPUT_FILE.name}
        print("\n".join(reading(rows_dir=rows_dir, **files)[1]))
        return
    if a.what == "part":
        if a.part is None:
            ap.error("--part is needed")
        out = sp6.part_file(omega, n, chunk, a.part, a.of, parts_dir)
        if out.exists():
            raise SystemExit(f"{out} exists; a committed part is never rerun (docstring)")
        out.parent.mkdir(parents=True, exist_ok=True)
        host = host_info()
        res = sp6.run_part(omega, n, chunk, a.part, a.of)
        res["host"] = host
        res["label"] = ("rule SP11's part of its row (sp11_shr_p_chunk14.py): sp6_shr_p_ld.run_part unchanged at "
                        "chunk 1000, vectors_free_ld over this part's chunks; each long-double vector as [hi, lo] "
                        "with hi + lo exact; host: where it ran")
        out.write_text(json.dumps(res) + "\n")
        print(out, res["seconds"], "s")
        return
    rows_dir.mkdir(parents=True, exist_ok=True)
    row = sp6.combine(omega, n, chunk, a.of, parts_dir=parts_dir, noise_ld=True)
    row["label"] = ("rule SP11's row (sp11_shr_p_chunk14.py): SP10's row of S_HR of 2^3P at Omega = 14 with the chunk "
                    "size 1000, basis-function sums in long double (SP6's code), from " + str(a.of) + " parts; the "
                    "noise factor formed in long double (SP7's)")
    row_file(rows_dir).write_text(json.dumps(row, indent=1) + "\n")
    print(json.dumps({k: row[k] for k in ("omega", "quadrature_n", "chunk", "N", "norm_ratio", "seconds")}))


if __name__ == "__main__":
    main()
