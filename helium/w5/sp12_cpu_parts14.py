#!/usr/bin/env python3
"""Task W5, run 60: rule SP12: part 0 of rule SP11's Omega = 14 row of S_HR(2^3P) and part 0 of rule SP10's, each
run again on this run's CPU and compared, component by component, with the committed part of the same chunks: a
direct measurement of the CPU dependence that SP11's reading left open (estimates; a measurement, no value of S_HR).

    OMP_NUM_THREADS=1 python helium/w5/sp12_cpu_parts14.py part --which sp11   # SP11's part 0 of 6 (chunk 1000) again
    OMP_NUM_THREADS=1 python helium/w5/sp12_cpu_parts14.py part --which sp10   # SP10's part 0 of 6 (chunk 1500) again
    python helium/w5/sp12_cpu_parts14.py reading                               # rule SP12 on the four parts

Why (NOTES 68c to 68e, 68h item 3). SP11's row (14, 8, 1000) differs from SP10's (14, 8, 1500) in two things: the
chunk size, and the CPU its parts ran on (SP11's: an Intel Xeon 6975P-C; SP10's: an AMD EPYC 7763; their host
records). Every component of the two right-hand sides Af and Bf moved, by 5.9e-8 and 1.8e-8 relative (root mean
square), while a regrouping of long-double sums moves them by about 1e-18 (SP9, one basis down). So the chunk size
alone cannot have moved them through the rounding of the sums. SP11 named the CPU as the likeliest cause: the
state's double-precision fields at the points (psi, its gradient and Hessian, formed by numpy and OpenBLAS) go
through CPU-dependent kernels, and a probe (omega14_kernel_probe.py, not a rule) found that switching OpenBLAS's
kernels on one machine changes those fields at Omega = 14 by about 1e-13 of their largest entry. The probe did not
show that this accounts for all of the 6e-8. One more candidate is the chunk size itself through the fields: they
are formed chunk by chunk, so a chunk's shape could change the blocking of a matrix product and with it the last
bits of a field. This rule separates the two causes. This run's runner is an AMD EPYC 7763, the CPU model of
SP10's parts, so both comparisons below can be made here:
  - the CPU test: SP11's part 0 (chunk 1000) run again here, against SP11's committed part 0 (Intel). Only the
    machine differs.
  - the control: SP10's part 0 (chunk 1500) run again here, against SP10's committed part 0 (the same CPU model).
    Nothing should differ; if something does, the code does not reproduce itself on one CPU model and the CPU test
    cannot be read.
The code is unchanged: since SP10's commit (651a59d) only helium/TASKS.md and helium/w5/NOTES.md were modified
under helium/ (git diff --name-status, checked before this rule was written); every other change added files.
numpy is 2.5.5 here, as in both committed parts' host records.

RULE SP12 (written and pushed before either part existed; PREREGISTRATION.md section 2, in the form of SP9 to SP11):
  - Production parts, fixed now: part 0 of 6 of (Omega, quadrature order, chunk) = (14, 8, 1000), SP11's row, and
    part 0 of 6 of (14, 8, 1500), SP10's row; SP6's code unchanged (sp6_shr_p_ld.run_part), one process and one
    thread each, with SP11's host record (CPU, platform, numpy, Python, commit, OpenBLAS kernel, numpy's CPU
    features), stored in sp12_rows/parts/ under SP6's file names. The part command refuses to run a part that
    exists; a part that fails before its file is written is run again from scratch with the same arguments, and the
    journal says so. Nothing else counts as a part of SP12. No `combine`, no value.
  - Measured, for each pair (the part run here, the committed part of the same row):
      (a) the part's own Af and Bf (sp9_shr_p_chunk.rhs of the part's eight outputs) and its 13 basis vectors,
          compared by sp9_shr_p_chunk.component_rounding: the relative change of every component of Af and Bf (root
          mean square and largest) and the number of components of the 13 basis vectors that differ; the largest
          norm-wise relative change ||v_new - v_old|| / ||v_old|| over the 13 vectors; and how many of the part's
          scalar sums differ, and by how much (relative);
      (b) the row with its part 0 replaced by the part run here, against the committed row's six parts
          (component_rounding of the two sets of six parts): rho = max(rms relative change of Af, of Bf). This puts
          the change on the scale of SP11's measurement, rho_11 = max(5.90e-8, 1.84e-8) as stored in
          sp11_reading.json.
  - Reading, fixed now (it gives no value of S_HR, and changes no rule, total or table). With rho_c from the control
    and rho_m from the CPU test, both by (b):
      (N) rho_c > rho_11 / 1000: the code does not reproduce its own components on one CPU model at the level this
          test needs; the CPU test is not read (its numbers are printed).
      Otherwise, by rho_m:
      (M) rho_m >= rho_11 / 10: changing only the machine, for a sixth of the points, moves the row's components
          by at least a tenth of what SP11 measured: the machine is a main cause of SP11's component change, so
          SP11's Delta (3.2e-6) is mostly a machine dependence, and a value from an Omega = 14 row depends on the
          CPU it ran on by about that much.
      (G) rho_m <= rho_11 / 1000: the machine moves them by at most a thousandth of SP11's change from a sixth of
          the points: the machine is not the cause, so the chunk size is (through the fields, as the rounding of
          the sums is far too small), and the CPU need not be recorded as a source of uncertainty at Omega = 14.
      (P) otherwise: the machine is part of the cause, or part 0 is not typical of the row.
    If the machine caused all of SP11's change and part 0 is a typical sixth of the row, rho_m would be about
    rho_11 / 6 to rho_11 / sqrt(6) (changes that add up along or across the parts), above the line of (M). One part
    is one sample; the reading says no more than that.
  - Checks; if one fails, the rule gives no reading:
    (1) each part run here is part 0 of 6 of its row, in long double with a 64-bit mantissa, one thread, with a host
        record; its N (1360), energy (22 digits), chunk range, number of chunks and number of points equal those of
        the committed part it is compared with;
    (2) the CPUs are as this test needs: the control's part ran on the CPU model of SP10's committed part 0, and the
        CPU test's part on a CPU model other than that of SP11's committed part 0;
    (3) SP11's reading file is its committed result: rule SP11, reading "A", all six checks passing, and the
        component change rho_11 stored there;
    (4) the comparisons cover all 1360 components of Af and Bf and all 17,680 components of the 13 basis vectors,
        each of the committed components of Af and Bf nonzero, in long double with a 64-bit mantissa.
  - Also printed: for each pair, (a)'s numbers, the host records, and the two parts' times.
SP11, SP10, SP7 and S14 stand as applied; SP12 changes none of them, and nothing here changes a total or the
per-term table. A rule that gives no reading is not changed afterwards; a new rule would say what it knew.

Not blind, and it cannot be: SP10's and SP11's rows, parts, values and readings, the kernel probe and the printed
value were known. No part of either row had been run a second time before the push. A forecast written before the
parts (not a rule): the control should be identical bit for bit (same code, same numpy, same CPU model, one
thread); the probe points to (M), but the probe's field changes (about 1e-13) are far below 6e-8, so (P) or (G) would
not be a contradiction of anything measured so far.
Everything here is an **estimate** (quadrature; rounding sampled once on one part).
"""

import argparse
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sp6_shr_p_ld as sp6  # noqa: E402
import sp9_shr_p_chunk as sp9  # noqa: E402
import sp10_shr_p_omega14 as sp10  # noqa: E402
import sp11_shr_p_chunk14 as sp11  # noqa: E402

LD = np.longdouble
PART, OF = 0, 6
ROWS = {"sp11": sp11.ROW, "sp10": sp10.ROW}                 # (14, 8, 1000) and (14, 8, 1500)
COMMITTED_PARTS = {"sp11": sp11.PARTS_DIR, "sp10": sp10.PARTS_DIR}
N_ROW = sp10.N_ROW                                          # 1360
N_BASIS_COMPONENTS = 13 * N_ROW                             # 17,680
ROWS_DIR = HERE / "sp12_rows"
PARTS_DIR = ROWS_DIR / "parts"
READING_FILE = HERE / "sp12_reading.json"
OUTPUT_FILE = HERE / "sp12_reading_output.txt"
SP11_READING_FILE = sp11.READING_FILE
M_FRACTION, G_FRACTION = 0.1, 1e-3                          # lines of (M) and (G), and of (N), in units of rho_11
SP11_CHECKS = ("1_parts", "2_norm", "3_same_state_and_points", "4_c3_c4", "5_sp10", "6_components")
VECTOR_KEYS = sp9.VECTOR_KEYS                               # ("vectors", "weak", "free")
SUM_KEYS = ("sums", "fsums")


def part_file(which, d=PARTS_DIR):
    return sp6.part_file(*ROWS[which], PART, OF, d)


def committed_part_file(which, parts_dirs=None):
    d = (parts_dirs or COMMITTED_PARTS)[which]
    return sp6.part_file(*ROWS[which], PART, OF, d)


def load_json(f):
    f = pathlib.Path(f)
    return json.loads(f.read_text()) if f.exists() else None


def load_committed_parts(which, parts_dirs=None):
    d = (parts_dirs or COMMITTED_PARTS)[which]
    return sp9.load_parts(ROWS[which], OF, d)


def vector_norm_changes(new, old):
    """The largest norm-wise relative change ||v_new - v_old|| / ||v_old|| over the 13 basis vectors of two parts,
    and the vector it belongs to (long double)."""
    worst, name = 0.0, None
    for key in VECTOR_KEYS:
        for k in old[key]:
            a_, b_ = sp6.join_ld(*new[key][k]), sp6.join_ld(*old[key][k])
            nb = float(np.sqrt(np.sum(b_ * b_)))
            ch = float(np.sqrt(np.sum((a_ - b_) * (a_ - b_)))) / nb if nb > 0 else math.inf
            if ch > worst or name is None:
                worst, name = ch, f"{key}.{k}"
    return worst, name


def sum_changes(new, old):
    """How many of a part's scalar sums differ from the committed part's, and the largest relative change."""
    n, differ, worst = 0, 0, 0.0
    for key in SUM_KEYS:
        for k, b_ in old[key].items():
            a_ = new[key][k]
            n += 1
            if a_ != b_:
                differ += 1
                worst = max(worst, abs(a_ - b_) / abs(b_) if b_ != 0 else math.inf)
    return {"n": n, "n_differ": differ, "max_rel": worst}


def rho_of(comp):
    return max(comp["Af"]["rms_rel"], comp["Bf"]["rms_rel"])


def compare_pair(new, old_parts):
    """(a) the part run here against the committed part 0, and (b) the row with part 0 replaced against the
    committed row (both by sp9.component_rounding)."""
    old = old_parts[PART]
    own = sp9.component_rounding([new], [old])
    swapped = [new if k == PART else p for k, p in enumerate(old_parts)]
    row = sp9.component_rounding(swapped, old_parts)
    worst, name = vector_norm_changes(new, old)
    return {"part": own, "row": row, "vector_norm_max": worst, "vector_norm_max_of": name,
            "sums": sum_changes(new, old)}


def part_matches(new, old, row):
    """Check (1) for one part run here against the committed part it is compared with."""
    return bool(new.get("part") == PART and new.get("of") == OF
                and (new.get("omega"), new.get("quadrature_n"), new.get("chunk")) == row
                and new.get("arithmetic") == "longdouble" and new.get("longdouble_mantissa_bits") == 64
                and str(new.get("threads")) == "1" and isinstance(new.get("host"), dict) and new["host"].get("cpu")
                and new.get("N") == N_ROW and old.get("N") == N_ROW and new.get("E") == old.get("E")
                and new.get("chunk_range") == old.get("chunk_range") and new.get("n_chunks") == old.get("n_chunks")
                and new.get("n_points") == old.get("n_points") and old.get("part") == PART and old.get("of") == OF
                and (old.get("omega"), old.get("quadrature_n"), old.get("chunk")) == row)


def covers(comp):
    return bool(not comp.get("size_mismatch")
                and all(comp.get(k, {}).get("n") == N_ROW and comp[k].get("nonzero") is True for k in ("Af", "Bf"))
                and comp.get("basis_vectors", {}).get("n") == N_BASIS_COMPONENTS
                and comp.get("mantissa_bits") == [64] and comp.get("arithmetic") == ["longdouble"])


def classify(rho_c, rho_m, rho_11):
    if rho_c > G_FRACTION * rho_11:
        return "N"
    if rho_m >= M_FRACTION * rho_11:
        return "M"
    if rho_m <= G_FRACTION * rho_11:
        return "G"
    return "P"


READINGS = {
    "N": "(N) the code does not reproduce its own components on one CPU model at the level this test needs; the CPU "
         "test is not read",
    "M": "(M) changing only the machine, for a sixth of the points, moves the row's components by at least a tenth of "
         "SP11's change: the machine is a main cause, so SP11's Delta is mostly a machine dependence, and a value "
         "from an Omega = 14 row depends on the CPU it ran on by about that much",
    "G": "(G) the machine moves the components by at most a thousandth of SP11's change from a sixth of the points: "
         "the machine is not the cause, so the chunk size is (through the fields)",
    "P": "(P) the machine is part of the cause, or part 0 is not typical of the row",
}


def apply_rule(new, old_parts, sp11_reading):
    """Rule SP12 on the two parts run here ({'sp11': part, 'sp10': part}), the committed parts of both rows
    ({'sp11': [six parts], 'sp10': [six parts]}) and SP11's reading file. Returns the checks, and the measurement
    and the reading if every check passes."""
    checks = {}
    if (sp11_reading is None or any(new.get(w) is None for w in ROWS)
            or any(not old_parts.get(w) or len(old_parts[w]) != OF for w in ROWS)):
        return {"reading": None, "checks": {"inputs_present": False},
                "notes": ["missing a part run here, a committed part of SP10's or SP11's row, or SP11's reading"]}
    checks["1_parts"] = bool(all(part_matches(new[w], old_parts[w][PART], ROWS[w]) for w in ROWS))
    cpu = {w: ((new[w].get("host") or {}).get("cpu"), (old_parts[w][PART].get("host") or {}).get("cpu"))
           for w in ROWS}
    checks["2_cpus"] = bool(all(cpu[w][0] and cpu[w][1] for w in ROWS)
                            and cpu["sp10"][0] == cpu["sp10"][1] and cpu["sp11"][0] != cpu["sp11"][1])
    sc = sp11_reading.get("checks", {})
    comp11 = sp11_reading.get("components") or {}
    have = all(isinstance(comp11.get(k, {}).get("rms_rel"), float) for k in ("Af", "Bf"))
    checks["3_sp11"] = bool(sp11_reading.get("rule") == "SP11" and sp11_reading.get("reading") == "A"
                            and set(sc) == set(SP11_CHECKS) and all(sc.values()) and have)
    out = {"checks": checks, "cpus": {w: {"here": cpu[w][0], "committed": cpu[w][1]} for w in ROWS}}
    if not have:
        out["reading"] = None
        return out
    cmp_ = {w: compare_pair(new[w], old_parts[w]) for w in ROWS}
    out["comparisons"] = cmp_
    checks["4_coverage"] = bool(all(covers(cmp_[w]["part"]) and covers(cmp_[w]["row"]) for w in ROWS))
    rho_11 = rho_of(comp11)
    rho_c, rho_m = rho_of(cmp_["sp10"]["row"]), rho_of(cmp_["sp11"]["row"])
    out.update({"rho_11": rho_11, "rho_c": rho_c, "rho_m": rho_m, "rho_c_over_rho_11": rho_c / rho_11,
                "rho_m_over_rho_11": rho_m / rho_11, "line_M": M_FRACTION * rho_11, "line_G": G_FRACTION * rho_11,
                "control_identical": bool(cmp_["sp10"]["part"]["basis_vectors"]["n_differ"] == 0
                                          and cmp_["sp10"]["sums"]["n_differ"] == 0)})
    if not all(checks.values()):
        out["reading"] = None
        return out
    out["reading"] = classify(rho_c, rho_m, rho_11)
    return out


def host_line(h):
    h = h or {}
    return (f"{h.get('cpu')}; OpenBLAS kernel {h.get('openblas_kernel', 'not recorded')}; numpy {h.get('numpy')}; "
            f"commit {str(h.get('commit'))[:7]}")


def reading(parts_dir=PARTS_DIR, committed_dirs=None, sp11_reading_file=SP11_READING_FILE, write=True,
            reading_file=READING_FILE, output_file=OUTPUT_FILE):
    parts_dir = pathlib.Path(parts_dir)
    new = {w: load_json(part_file(w, parts_dir)) for w in ROWS}
    old_parts = {w: load_committed_parts(w, committed_dirs) for w in ROWS}
    res = apply_rule(new, old_parts, load_json(sp11_reading_file))
    res["rule"] = "SP12"
    lines = ["W5 run 60: rule SP12 (helium/w5/sp12_cpu_parts14.py): part 0 of SP11's and of SP10's Omega = 14 rows of "
             "S_HR(2^3P), each run again on this run's CPU and compared with the committed part; estimates; a "
             "measurement, no value of S_HR; no printed number here", ""]
    if "inputs_present" in res["checks"]:
        lines += res["notes"]
    else:
        names = {"sp11": "CPU test: SP11's part 0 (chunk 1000)", "sp10": "control: SP10's part 0 (chunk 1500)"}
        for w in ("sp11", "sp10"):
            lines.append(names[w])
            lines.append(f"  run here:   {host_line(new[w].get('host'))}; {new[w].get('seconds')} s")
            lines.append(f"  committed:  {host_line(old_parts[w][PART].get('host'))}; "
                         f"{old_parts[w][PART].get('seconds')} s")
            c = res.get("comparisons", {}).get(w)
            if c is None:
                continue
            p, r = c["part"], c["row"]
            lines.append("  (a) the part: Af rms %.2e max %.2e (%d of %d differ); Bf rms %.2e max %.2e (%d of %d "
                         "differ); the 13 basis vectors: %d of %d components differ, largest norm-wise change %.2e "
                         "(%s); scalar sums: %d of %d differ, largest %.2e"
                         % (p["Af"]["rms_rel"], p["Af"]["max_rel"], p["Af"]["n_differ"], p["Af"]["n"],
                            p["Bf"]["rms_rel"], p["Bf"]["max_rel"], p["Bf"]["n_differ"], p["Bf"]["n"],
                            p["basis_vectors"]["n_differ"], p["basis_vectors"]["n"], c["vector_norm_max"],
                            c["vector_norm_max_of"], c["sums"]["n_differ"], c["sums"]["n"], c["sums"]["max_rel"]))
            lines.append("  (b) the row with part 0 replaced: Af rms %.2e max %.2e; Bf rms %.2e max %.2e"
                         % (r["Af"]["rms_rel"], r["Af"]["max_rel"], r["Bf"]["rms_rel"], r["Bf"]["max_rel"]))
        lines += ["", "checks: " + ", ".join(f"{k} {'pass' if ok else 'FAIL'}" for k, ok in res["checks"].items()),
                  ""]
        if "rho_11" in res:
            lines.append(f"rho_11 (SP11's change, max of Af and Bf rms) = {res['rho_11']:.3e}; lines: (M) at "
                         f"{res['line_M']:.3e}, (G) and (N) at {res['line_G']:.3e}")
            lines.append(f"control rho_c = {res['rho_c']:.3e} ({res['rho_c_over_rho_11']:.2e} rho_11); identical bit "
                         f"for bit: {res['control_identical']}")
            lines.append(f"CPU test rho_m = {res['rho_m']:.3e} ({res['rho_m_over_rho_11']:.2e} rho_11)")
        if res["reading"] is None:
            lines.append("no reading (a check failed; rule SP12 gives no reading and is not changed)")
        else:
            lines.append("reading: " + READINGS[res["reading"]])
    if write:
        pathlib.Path(reading_file).write_text(json.dumps(res, indent=1, default=str) + "\n")
        pathlib.Path(output_file).write_text("\n".join(lines) + "\n")
    return res, lines


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=("part", "reading"))
    ap.add_argument("--which", choices=tuple(ROWS))
    ap.add_argument("--outdir", help="folder for the parts run here (default sp12_rows/parts/); with reading, the "
                                     "reading files go to its parent")
    a = ap.parse_args()
    parts_dir = PARTS_DIR if a.outdir is None else pathlib.Path(a.outdir)
    if a.what == "reading":
        files = {} if a.outdir is None else {"reading_file": parts_dir.parent / READING_FILE.name,
                                             "output_file": parts_dir.parent / OUTPUT_FILE.name}
        print("\n".join(reading(parts_dir=parts_dir, **files)[1]))
        return
    if a.which is None:
        ap.error("--which is needed")
    out = part_file(a.which, parts_dir)
    if out.exists():
        raise SystemExit(f"{out} exists; a part of SP12 is never run twice (docstring)")
    out.parent.mkdir(parents=True, exist_ok=True)
    omega, n, chunk = ROWS[a.which]
    host = sp11.host_info()
    res = sp6.run_part(omega, n, chunk, PART, OF)
    res["host"] = host
    res["label"] = (f"rule SP12's part (sp12_cpu_parts14.py): part {PART} of {OF} of {a.which.upper()}'s row "
                    f"{ROWS[a.which]} run again, sp6_shr_p_ld.run_part unchanged; each long-double vector as [hi, lo] "
                    "with hi + lo exact; host: where it ran")
    out.write_text(json.dumps(res) + "\n")
    print(out, res["seconds"], "s")


if __name__ == "__main__":
    main()
