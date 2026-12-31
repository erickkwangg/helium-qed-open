#!/usr/bin/env python3
"""Task W5, run 55: rule SP9: rule SP8's Omega = 12 row of S_HR(2^3P) again, with only the chunk size changed, which
measures the rounding of its long-double sums instead of modelling it (estimates; a measurement, no value of S_HR).

    OMP_NUM_THREADS=1 python helium/w5/sp9_shr_p_chunk.py part --part 0 --of 4   # one part of the row (12, 8, 1000)
    OMP_NUM_THREADS=1 python helium/w5/sp9_shr_p_chunk.py combine               # the row from its four parts
    python helium/w5/sp9_shr_p_chunk.py reading                                  # rule SP9 on the two rows

Why (NOTES 63d, 63h item 3). Rule SP8's row (12, 8, 1500) gave no value: its basis steps do not fall (D10 = s_10 -
s_8 = +1.907e-5, D12 = s_12 - s_10 = -4.070e-5). Its noise term, a model of rounding (each component of the two
right-hand sides Af and Bf multiplied by 1 + 1e-16 x a standard normal, in long double), is 2.48e-5 there, the size
of D12, against 7.9e-8 at Omega = 10. So that row cannot tell an irregular basis step from rounding. At Omega = 10
the double model (1e-13) was about 240 times the rounding measured in long double (NOTES 61d), so the model may be
generous here too; that is not tested. This rule measures the rounding of the long-double sums at Omega = 12.

What the chunk size does (sp6_shr_p_ld.vectors_free_ld and apply_coefficients, unchanged): the quadrature's points
are taken in chunks of `chunk` consecutive points; for each chunk, the sum over its points of every basis vector is
one long-double matrix product per factor (numpy's long-double matmul adds term after term: checked before the push
on 3,000 terms against a loop), and the chunk sums are added to the running totals one after another; the four
parts are added in the order 0, ..., 3. Changing the chunk size from 1500 to 1000 regroups every one of these sums
and so changes their rounding. It changes no point, weight, basis function or exponent. What is formed point by
point (the state's fields, the coefficients of the factors, the factors themselves) is computed by the same lines;
the double-precision fields of the state may differ in their last bit, if a matrix product's blocking depends on the
chunk's length, but such an error is the same for every basis function and is not amplified (SP6's docstring). So
the difference of the two rows samples the rounding of the sums; it does not sample the rounding of the per-point
long-double products and basis-function values, which is the same in both rows. (A sum of M terms collects rounding at every one of its M additions, at the size of the
running total, while each product is rounded once, at the size of its term; so the sums' part is expected to be the
larger one. That is an argument, not a measurement.) The double-precision scalar sums are regrouped too; they enter
the value without the basis's amplification.

RULE SP9 (written and pushed before its row existed; PREREGISTRATION.md section 2, in the form of SP6 to SP8):
  - Production row, fixed now: (Omega, quadrature order, chunk) = (12, 8, 1000), N = 910: SP8's row with only the
    chunk size changed. SP8's code unchanged: sp6_shr_p_ld.run_part over K = 4 parts of the chunks
    (sp4_shr_p.chunk_starts), one process and one thread each, stored as SP6's parts are, and sp6_shr_p_ld.combine
    with noise_ld=True (SP7's noise factor: three draws at 1e-16, the same seed as SP8's). No second pass. Nothing
    else counts as a row of SP9.
  - Measured: Delta = s(1000) - s(1500), the "both" value of this row minus that of SP8's committed row
    (sp8_rows/omega12_n8_chunk1500.json); and, from the two rows' committed parts summed by sp6_shr_p_ld.add_parts,
    the relative change of every component of the two right-hand sides Af and Bf (formed as pfree_trial.trial_row
    forms them), |change| / |SP8's component|: its root mean square rho_A, rho_B and its largest value.
  - Reading, fixed now (it gives no value of S_HR, and changes no rule, total or table). With R = |Delta| and
    D12 = -4.070e-5 as stored in SP8's value file:
      (A) R <= |D12| / 10: the rounding of the long-double sums does not explain D12, so D12 is a basis step and
          the convergence of the "both" form is irregular at about 4e-5. Next, under a rule pushed first: a third
          basis step (Omega = 14) or another extrapolation, before any u from basis steps.
      (B) R >= |D12| / 2: the rounding of the sums is of D12's size, so long-double rows at Omega = 12 cannot set a
          basis step at this level. Next: finer sums (double-double; new code, likely a needs-spark task).
      (C) otherwise: undecided; both of the above.
    R is a single sample: the difference of two roundings. For two independent Gaussian errors of equal size, |Delta|
    falls below a tenth of its typical size about 8 % of the time, so (A) on its own is not proof. Printed with it,
    not part of the reading: the model scaled to the measurement, SP8's noise term x max(rho_A, rho_B) / (sqrt(2) x
    1e-16) (the model's per-component size is 1e-16; a difference of two samples is about sqrt(2) times one).
  - Checks; if one fails, the rule gives no reading:
    (1) the row is made of exactly the parts 0, ..., 3 of 4, which cover each of its chunks once (sp4.parts_check),
        in long double with a 64-bit mantissa; it is (12, 8, 1000) with N = 910 and SP7's noise factor; it has the
        N and the energy (22 digits) of SP8's row;
    (2) the quadrature reproduces the state's exact norm, |<psi|psi>_quadrature / s - 1| <= 1e-6;
    (3) the row gives SP8's <H_R> and <H_R'> to 1e-9 relative (SP6's tolerance): the same state on the same points;
    (4) check C3 <= 1e-3 and each of the three parts of check C4 <= 1e-5 in absolute value (SP4's);
    (5) SP8's value file is SP8's committed result: rule SP8, no value, every check passing except (7), and its s_12
        and D12 are its row's "both" value and s_12 - s_10;
    (6) the component comparison covers all 910 components of Af and Bf, each of SP8's components nonzero, and
        both sets of parts are long double with a 64-bit mantissa (SP8's parts as committed).
  - Also printed: Delta for every form, the noise changes of both rows (the same draws on rows that differ only by
    rounding), checks D2 (as trial_row forms it) and the orthogonality figure of both rows, and the number of
    components of the 13 basis vectors that differ between the two rows.
SP8, SP7 and S14 stand as applied; SP9 changes none of them, and nothing here changes a total or the per-term table.
A rule that gives no reading is not changed afterwards; a new rule would say what it knew.

Not blind, and it cannot be: SP8's row, value and output (above), SP7's, SP6's and SP4's rows and the printed value
were known. Nothing of a row at chunk 1000 had been formed before the push. What the rule fixes in advance is the
row, the measurement, the checks and the reading. Everything here is an **estimate** (quadrature; convergence with
the basis; rounding sampled once).
"""

import argparse
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pfree_trial as pf  # noqa: E402
import sp1_shr_p as sp1  # noqa: E402
import sp4_shr_p as sp4  # noqa: E402
import sp6_shr_p_ld as sp6  # noqa: E402
import sp8_shr_p_omega12 as sp8  # noqa: E402

LD = np.longdouble
ROW = (12, 8, 1000)
SP8_ROW = sp8.ROW                            # (12, 8, 1500)
N_ROW = sp8.N_ROW                            # 910
K_PARTS = sp6.K_PARTS                        # 4
ROWS_DIR = HERE / "sp9_rows"
PARTS_DIR = ROWS_DIR / "parts"
READING_FILE = HERE / "sp9_reading.json"
OUTPUT_FILE = HERE / "sp9_reading_output.txt"
SP8_ROWS = sp8.ROWS_DIR
SP8_PARTS = sp8.PARTS_DIR
SP8_VALUE_FILE = sp8.VALUE_FILE
A_FRACTION, B_FRACTION = 0.1, 0.5            # the reading's two lines, as fractions of |D12|
MODEL_EPS = sp6.NOISE_EPS_LD                 # 1e-16, the model's per-component size
TOL_NORM, TOL_H, TOL_C3, TOL_C4 = sp6.TOL_NORM, sp6.TOL_H, sp6.TOL_C3, sp6.TOL_C4
SP8_CHECKS = ("1_parts", "2_norm", "3_second_pass_and_energy", "4_c3_c4", "5_d2_exact_ortho", "7_steps_fall",
              "8_sq1", "9_sp7", "6_noise_asymmetry")
FORMS, OTHER_FORMS = sp6.FORMS, sp6.OTHER_FORMS
VECTOR_KEYS = ("vectors", "weak", "free")


def part_file(part, of=K_PARTS, d=PARTS_DIR):
    return sp6.part_file(*ROW, part, of, d)


def row_file(d=ROWS_DIR):
    return sp6.row_file(*ROW, d=d)


def load_json(f):
    f = pathlib.Path(f)
    return json.loads(f.read_text()) if f.exists() else None


def load_parts(row, of, parts_dir):
    files = [sp6.part_file(*row, k, of, parts_dir) for k in range(of)]
    if not all(f.exists() for f in files):
        return None
    return [json.loads(f.read_text()) for f in files]


def rhs(vectors):
    """The "both" form's two right-hand sides Af and Bf from vectors_free_ld's eight outputs (trial_row's lines)."""
    b, bp, gv, gp, sums, weak, free, fsums = vectors
    gvw = gv + weak["qr"]
    gP = free["gP_lap"]
    return b - gvw - gP, bp - sp1.QPRIME_OVER_Q * gvw - pf.KAPPA * gP


def component_rounding(parts_new, parts_old):
    """The relative change of every component of Af and Bf from the old parts' sum to the new parts' sum (long
    double), and the number of components of the 13 basis vectors that differ."""
    va, vb = sp6.add_parts(parts_new), sp6.add_parts(parts_old)
    out = {"mantissa_bits": sorted({p["longdouble_mantissa_bits"] for p in parts_new + parts_old}),
           "arithmetic": sorted({p["arithmetic"] for p in parts_new + parts_old})}
    if any(x.shape != y.shape for x, y in zip(rhs(va), rhs(vb))):
        out["size_mismatch"] = True
        return out
    for name, x, y in zip(("Af", "Bf"), rhs(va), rhs(vb)):
        nonzero = bool(np.all(y != 0))
        rel = np.abs((x - y) / np.where(y != 0, y, LD(1)))
        out[name] = {"n": int(y.size), "nonzero": nonzero, "rms_rel": float(np.sqrt(np.mean(rel * rel))),
                     "max_rel": float(np.max(rel)), "n_differ": int(np.sum(x != y))}
    differ, total = 0, 0
    for key in VECTOR_KEYS:
        for k in parts_new[0][key]:
            a_ = sum(sp6.join_ld(*p[key][k]) for p in parts_new)
            b_ = sum(sp6.join_ld(*p[key][k]) for p in parts_old)
            differ += int(np.sum(a_ != b_))
            total += int(a_.size)
    out["basis_vectors"] = {"n_differ": differ, "n": total}
    return out


def classify(R, d12):
    if R <= A_FRACTION * abs(d12):
        return "A"
    if R >= B_FRACTION * abs(d12):
        return "B"
    return "C"


READINGS = {
    "A": "(A) the rounding of the long-double sums does not explain D12: D12 is a basis step, and the convergence of "
         "the 'both' form is irregular at about 4e-5; next, a third basis step (Omega = 14) or another "
         "extrapolation, under a rule pushed first",
    "B": "(B) the rounding of the sums is of D12's size: long-double rows at Omega = 12 cannot set a basis step at "
         "this level; next, finer sums (double-double, new code)",
    "C": "(C) undecided: both a third basis step and finer sums",
}


def apply_rule(row, sp8_row, sp8_val, comp):
    """Rule SP9 on its row, SP8's committed row and value file, and the component comparison of the two rows' parts.
    Returns a dict with the checks, and the measurement and the reading if every check passes."""
    checks, notes = {}, []
    if row is None or sp8_row is None or sp8_val is None or comp is None:
        return {"reading": None, "checks": {"inputs_present": False},
                "notes": ["missing SP9's row or parts, or SP8's row, parts or value file"]}
    pp = row.get("sp6_parts", {})
    checks["1_parts"] = bool(pp.get("of") == K_PARTS and str(pp.get("check", "")).startswith("parts 0..")
                             and pp.get("E_parts") == row["E"] and pp.get("N_parts") == row["N"]
                             and row.get("arithmetic") == "longdouble" and row.get("noise_ld") is True
                             and (row["omega"], row["quadrature_n"], row["chunk"]) == ROW and row["N"] == N_ROW
                             and row["N"] == sp8_row["N"] and row["E"] == sp8_row["E"])
    checks["2_norm"] = bool(abs(row["norm_ratio"] - 1) <= TOL_NORM)
    c3 = True
    for k in ("H_R", "H_R_prime"):
        rel = (float(row[k]) - float(sp8_row[k])) / abs(float(sp8_row[k]))
        notes.append("check 3: <%s> minus SP8's, relative %+.2e (at most %.0e)" % (k, rel, TOL_H))
        c3 = c3 and abs(rel) <= TOL_H
    checks["3_same_state_and_points"] = bool(c3)
    checks["4_c3_c4"] = bool(row["checkC3_rel"] <= TOL_C3 and abs(row["checkC4_gPq_rel"]) <= TOL_C4
                             and abs(row["checkC4_gPU_rel"]) <= TOL_C4 and abs(row["checkC4_lap_rel"]) <= TOL_C4)
    sc = sp8_val.get("checks", {})
    s12_old = sp8_row["forms"]["both"]["value"]
    have = all(isinstance(sp8_val.get(k), float) for k in ("s_12", "s_10", "D12"))
    checks["5_sp8"] = bool(have and sp8_val.get("rule") == "SP8" and sp8_val.get("value") is None
                           and set(sc) == set(SP8_CHECKS) and sc.get("7_steps_fall") is False
                           and all(v for k, v in sc.items() if k != "7_steps_fall")
                           and sp8_val["s_12"] == s12_old and sp8_val["D12"] == sp8_val["s_12"] - sp8_val["s_10"]
                           and (sp8_row["omega"], sp8_row["quadrature_n"], sp8_row["chunk"]) == SP8_ROW)
    checks["6_components"] = bool(all(comp.get(k, {}).get("n") == N_ROW and comp[k].get("nonzero") is True
                                      for k in ("Af", "Bf"))
                                  and comp.get("mantissa_bits") == [64] and comp.get("arithmetic") == ["longdouble"])
    s_new = row["forms"]["both"]["value"]
    delta = s_new - s12_old
    out = {"checks": checks, "notes": notes, "s_new": s_new, "s_sp8": s12_old, "delta": delta}
    if not all(checks.values()):
        out["reading"] = None
        return out
    d12 = sp8_val["D12"]
    R = abs(delta)
    rho = max(comp["Af"]["rms_rel"], comp["Bf"]["rms_rel"])
    model = max(abs(x) for x in sp8_row["noise_changes_both"])
    out.update({"R": R, "D12": d12, "R_over_D12": R / abs(d12), "line_A": A_FRACTION * abs(d12),
                "line_B": B_FRACTION * abs(d12), "sp8_noise_term": model, "rho": rho,
                "model_scaled": model * rho / (math.sqrt(2) * MODEL_EPS), "R_over_noise_term": R / model})
    out["reading"] = classify(R, d12)
    return out


def reading(rows_dir=ROWS_DIR, sp8_rows=SP8_ROWS, sp8_parts=SP8_PARTS, sp8_value_file=SP8_VALUE_FILE, write=True,
            reading_file=READING_FILE, output_file=OUTPUT_FILE):
    rows_dir = pathlib.Path(rows_dir)
    row = load_json(row_file(rows_dir))
    sp8_row = load_json(sp6.row_file(*SP8_ROW, d=sp8_rows))
    sp8_val = load_json(sp8_value_file)
    parts_new = load_parts(ROW, K_PARTS, rows_dir / "parts")
    parts_old = load_parts(SP8_ROW, K_PARTS, sp8_parts)
    comp = component_rounding(parts_new, parts_old) if parts_new and parts_old else None
    res = apply_rule(row, sp8_row, sp8_val, comp)
    res["rule"] = "SP9"
    res["components"] = comp
    lines = ["W5 run 55: rule SP9 (helium/w5/sp9_shr_p_chunk.py): SP8's Omega = 12 row of S_HR(2^3P) with the chunk "
             "size 1000 instead of 1500, which measures the rounding of its long-double sums; estimates; a "
             "measurement, no value of S_HR; no printed number here", ""]
    if "inputs_present" in res["checks"]:
        lines += res["notes"]
    else:
        lines.append("forms: chunk 1000 (this row), chunk 1500 (SP8's row), difference")
        for f in FORMS:
            a_, b_ = row["forms"][f]["value"], sp8_row["forms"][f]["value"]
            lines.append(f"  {f:<14s} {a_:.12f}  {b_:.12f}  {a_ - b_:+.3e}")
        for f in OTHER_FORMS:
            a_, b_ = float(row[f]), float(sp8_row[f])
            lines.append(f"  {f:<14s} {a_:.12f}  {b_:.12f}  {a_ - b_:+.3e}")
        lines += ["", f"checks of the row: norm - 1 {row['norm_ratio'] - 1:+.1e}, C3 {row['checkC3_rel']:.1e}, C4 "
                  f"{row['checkC4_gPq_rel']:+.1e} {row['checkC4_gPU_rel']:+.1e} {row['checkC4_lap_rel']:+.1e}",
                  "noise changes (both, at 1e-16, the factor in long double): this row ["
                  + ", ".join(f"{x:+.3e}" for x in row["noise_changes_both"]) + "], SP8's ["
                  + ", ".join(f"{x:+.3e}" for x in sp8_row["noise_changes_both"]) + "]",
                  f"recorded: D2 as trial_row forms it {row['checkD2_dev'] / row['checkD2_scale']:+.2e} of its scale "
                  f"(SP8's {sp8_row['checkD2_dev'] / sp8_row['checkD2_scale']:+.2e}); largest |x^T S c_j / s| "
                  f"{row['ortho_check']:.2e} (SP8's {sp8_row['ortho_check']:.2e})",
                  f"parts {row['sp6_parts']['seconds_parts']} s; combine {row.get('seconds')} s"]
        c = res["components"]
        if c.get("size_mismatch"):
            lines.append("components: the two rows' vectors differ in size")
        else:
            lines.append("components, relative change from SP8's parts: Af rms %.2e max %.2e (%d of %d differ); Bf "
                         "rms %.2e max %.2e (%d of %d differ); the 13 basis vectors: %d of %d components differ"
                         % (c["Af"]["rms_rel"], c["Af"]["max_rel"], c["Af"]["n_differ"], c["Af"]["n"],
                            c["Bf"]["rms_rel"], c["Bf"]["max_rel"], c["Bf"]["n_differ"], c["Bf"]["n"],
                            c["basis_vectors"]["n_differ"], c["basis_vectors"]["n"]))
        lines += [""] + res["notes"] + [""]
        lines.append("checks: " + ", ".join(f"{k} {'pass' if ok else 'FAIL'}" for k, ok in res["checks"].items()))
        lines.append("")
        if res["reading"] is None:
            lines.append("no reading (a check failed; rule SP9 gives no reading and is not changed)")
        else:
            lines.append(f"Delta = s(1000) - s(1500) = {res['delta']:+.3e}; R = |Delta| = {res['R']:.3e}")
            lines.append(f"  against D12 = {res['D12']:+.3e}: R/|D12| = {res['R_over_D12']:.3e} (lines: A at "
                         f"{res['line_A']:.3e}, B at {res['line_B']:.3e})")
            lines.append(f"  against SP8's noise term {res['sp8_noise_term']:.3e}: R / noise term = "
                         f"{res['R_over_noise_term']:.3e}")
            lines.append(f"  printed, not part of the reading: the model scaled to the measured components, "
                         f"{res['sp8_noise_term']:.3e} x {res['rho']:.2e} / (sqrt 2 x 1e-16) = {res['model_scaled']:.3e}")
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
    ap.add_argument("--outdir", help="rows folder (default sp9_rows/); parts go to its parts/ subfolder; with "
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
        out.parent.mkdir(parents=True, exist_ok=True)
        res = sp6.run_part(omega, n, chunk, a.part, a.of)
        res["label"] = ("rule SP9's part of its row (sp9_shr_p_chunk.py): sp6_shr_p_ld.run_part unchanged at chunk "
                        "1000, vectors_free_ld over this part's chunks; each long-double vector as [hi, lo] with hi + "
                        "lo exact")
        out.write_text(json.dumps(res) + "\n")
        print(out, res["seconds"], "s")
        return
    rows_dir.mkdir(parents=True, exist_ok=True)
    row = sp6.combine(omega, n, chunk, a.of, parts_dir=parts_dir, noise_ld=True)
    row["label"] = ("rule SP9's row (sp9_shr_p_chunk.py): SP8's row of S_HR of 2^3P at Omega = 12 with the chunk size "
                    "1000, basis-function sums in long double (SP6's code), from " + str(a.of) + " parts; the noise "
                    "factor formed in long double (SP7's)")
    row_file(rows_dir).write_text(json.dumps(row, indent=1) + "\n")
    print(json.dumps({k: row[k] for k in ("omega", "quadrature_n", "chunk", "N", "norm_ratio", "seconds")}))


if __name__ == "__main__":
    main()
