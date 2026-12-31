#!/usr/bin/env python3
"""Task W5, run 57: S_HR of helium 2^3P by rule SP10: rule SP8's long-double row at the next basis, Omega = 14, which
gives a third basis step (estimates).

    OMP_NUM_THREADS=1 python helium/w5/sp10_shr_p_omega14.py part --part 0 --of 6   # one part of the row (14, 8, 1500)
    OMP_NUM_THREADS=1 python helium/w5/sp10_shr_p_omega14.py combine               # the row from its six parts
    OMP_NUM_THREADS=1 python helium/w5/sp10_shr_p_omega14.py checks                # SP8's second pass on the same parts
    python helium/w5/sp10_shr_p_omega14.py value                                    # rule SP10 on the row

Why (NOTES 65i item 2). Since rule S14 the per-term table compares rule SP7's S_HR(2^3P) = 190.798615831 (u 4.34e-5,
Omega = 10) with PYP21 Table 3's 190.798218(3): "more than 3U apart (unconfirmed)", 8.6 U. The "both" values at
Omega = 8, 10 and 12 are 190.798506768, 190.798525837 and 190.798485134: steps D10 = +1.907e-5 and D12 = -4.070e-5,
which do not fall, so rule SP8 (Omega = 12) gave no value. Rule SP9 measured the rounding of the long-double sums at
Omega = 12 (2.75e-8, one sample) and rule SQ2 the quadrature's share of D12 (about 9e-8): neither explains D12, so the
convergence with the basis is irregular at about 4e-5. Only a larger basis can say more. What it tests at the level
that matters here: the printed value lies 3.6e-4 to 4.0e-4 below ours, about ten times the steps; a basis step of
that size and sign at Omega = 14 would point to the basis, a step of the size of D10 and D12 would not.

RULE SP10 (written and pushed before any part of its row existed; PREREGISTRATION.md section 2, in the form of SP8):
  - Production row, fixed now: (Omega, quadrature order, chunk) = (14, 8, 1500), ea_prime.log_rule, run 47's "both"
    form, N = 1360, with SP6's long-double code unchanged (sp6_shr_p_ld.run_part and vectors_free_ld): K = 6 parts
    over the quadrature's chunks (sp4_shr_p.chunk_starts), one process and one thread each, stored as SP6's parts are,
    with the host each part ran on (CPU model, platform, numpy, Python and the repository's commit) added to its file.
    `combine` is SP6's with SP7's noise factor (sp6_shr_p_ld.combine with noise_ld=True: three draws at 1e-16, each
    factor formed in long double, the same seed as SP8's). Nothing else counts as a row of SP10.
  - How the parts run (65f's probe: about 20 minutes and 4.4 GB each; this runner has 15.6 GB): at most three at
    once, so in two waves of three, which may fall in different runs. numpy's long-double matrix products use no
    BLAS (BLAS has no long double), and the 512-bit arithmetic is python-flint's; the state's double-precision fields
    may go through OpenBLAS, whose kernels depend on the CPU, so a part run on another CPU could differ in the last
    bits of those fields, an error the same for every basis function and not amplified (SP9's docstring). The host
    record says where each part ran. A part is never rerun once committed (the command refuses); if one fails before
    its file is written, it is rerun from scratch with the same arguments, and the journal says so.
  - The second pass (`checks`), fixed now: SP8's (sp8_shr_p_omega12.run_checks, unchanged) on the six parts summed
    in the order 0, ..., 5: check D2 in exact form, the orthogonality of the value's two columns, and the "both"
    smooth part, <H_R> and <H_R'> a second time.
  - Value: S = s_14 + SQ1's correction, where s_14 is the "both" value of the row and SQ1's correction is the order
    correction D8 + d10 + d12 = 8.999e-5 that rule SQ1 stored for 2^3P (sq1_value.json), unchanged, as SP6 to SP8.
  - u, added linearly:
      the Omega term: the larger of 2 |D14| and the geometric tail |D14| r / (1 - r), where D14 = s_14 - s_12,
        D12 = s_12 - s_10 and r = |D14| / |D12|; s_12 is the "both" value of SP8's committed row (12, 8, 1500) and
        s_10 SP7's s_LD (section 2: twice the change between the two largest bases, or the spread of an extrapolation
        if that is larger; SP8's form one basis up);
      SQ1's order term for 2^3P as SQ1 stored it (1.63e-6), as SP6 to SP8;
      the rounding term of the new row: its noise model (the largest |change| of s_14 in its three draws at 1e-16)
        scaled to the rounding SP9 measured, model x rho / (sqrt(2) x 1e-16), with rho = max(rho_A, rho_B) =
        1.149e-18 from sp9_reading.json. This is the line SP9 printed for Omega = 12 (2.01e-7 there), applied one
        basis up. Why not the bare model, as SP8: the double model at Omega = 10 and the long-double one at 12 were
        about 240 and 900 times the rounding measured (NOTES 61d, 64c), and the long-double model grew 313 times from
        Omega = 10 to 12, so at Omega = 14 it may be
        5e-3 to 8e-3, which would say nothing about a step of 4e-5. The assumption made: the relative rounding of the
        components of Af and Bf is about the same at Omega = 14 as at Omega = 12 (the same points, weights, chunk
        and long-double sums; only the basis functions differ). It is an estimate and not measured at Omega = 14;
      the rounding term of s_12 (it enters D14 once): SP9's scaled model at Omega = 12, model_scaled in
        sp9_reading.json (2.01e-7), the same treatment one basis down;
      the rounding allowance of SQ1's two Omega = 8 double rows: 2 x the largest |noise change| stored in SP4's rows
        (8, 8, 1500) and (8, 10, 1500), as SP8 (they enter SQ1's D8 once each);
      the orthogonality term from the second pass, (|a_Af| |m_Bf| + |a_Bf| |m_Af|) / 2, as SP8;
      half the |asymmetry| of the "both" form at the new row.
    s_10's rounding enters only r, not D14, so it is not added.
  - Checks; if one fails, the rule gives no value:
    (1) the row is made of exactly the parts 0, ..., 5 of 6, which cover each of its chunks once (sp4.parts_check),
        in long double with a 64-bit mantissa; it is (14, 8, 1500) with N = 1360 and SP7's noise factor; the parts,
        the row and the second pass have the same N and the same energy (22 digits); every part records its host;
    (2) the quadrature reproduces the state's exact norm, |<psi|psi>_quadrature / s - 1| <= 1e-6;
    (3) the second pass gives the row's "both" smooth part, <H_R> and <H_R'> to 1e-12 relative, and the energy at
        Omega = 14 lies below SP8's at Omega = 12 (the Omega = 12 basis is part of the Omega = 14 one);
    (4) check C3 <= 1e-3 and each of the three parts of check C4 <= 1e-5 in absolute value (SP4's);
    (5) check D2 in exact form <= 1e-4 x its scale (SP5's tolerance), and the orthogonality term <= 1e-6 (SP8's);
    (6) the bare noise model and the half asymmetry each below 1 % of |value| (SP4's), so that the model's response
        is small and scales with the size of its draws;
    (7) the steps fall: |D14| < |D12|;
    (8) SQ1's file passes SP6's check (8) (as SP8's check 8, unchanged);
    (9) the earlier rules' files are as committed: SP8's value file is rule SP8 with no value, every check passing
        except (7), its s_12 the "both" value of SP8's row and its D12 = s_12 - s_10 with s_10 SP7's s_LD; SP9's
        reading file is rule SP9 with every check passing and reading (A), its rho the larger of its rho_A and rho_B,
        its s_sp8 SP8's s_12 and its model_scaled SP8's bare model x rho / (sqrt(2) x 1e-16); SP7's file passes all
        nine of its checks, has a value and its s_LD is the "both" value of its row (10, 8, 1500).
  - Reading, fixed now (printed with the value, or without one): if the rounding term of the new row is at least
    |D14| / 2, D14 is "rounding-limited": the row cannot tell that step from rounding, and the next step is to measure
    the rounding at Omega = 14 (a regrouped row, SP9's design: six more parts). Otherwise D14 is read as a basis step.
  - Also printed (not part of the value): D10, D12, D14 and r; the bare model; the other forms at Omega = 14 and their
    change from Omega = 12; check D2 and the largest |x^T S c_j / s| as trial_row forms them; SP10 - SP7 with both u.
  - What a later rule does with SP10 (fixed now, before the row): a later rule S15 (not yet written) puts SP10's value
    and u in place of SP7's S_HR(2^3P) if and only if SP10's u is smaller than SP7's (4.34e-5); and if
    |SP10 - SP7| > u(SP10) + u(SP7), S15 adds |SP10 - SP7| to the u it uses. Otherwise SP7 stays.
A rule that gives no value is not changed afterwards; a new rule would say what it knew. SP7, SP8, SP9, SQ1, SQ2 and
S14 stand as applied; SP10 changes none of them, and nothing here changes a total or the per-term table.

Not blind, and it cannot be: SP7's, SP8's, SP9's, SQ2's and SQ1's rows and values, the printed value, S14's table
(8.6 U) and the Omega = 14 probe's energy, time and memory (omega14_timing_probe_output.txt) were known; no S_HR at
Omega = 14 had been formed. A reading written before the row (not a rule): the bare model grew 198 times from
Omega = 8 to 10 (double, at 1e-13) and 313 times from 10 to 12 (long double, at 1e-16); one more such growth gives
about 5e-3 to 8e-3 at Omega = 14, so the rounding term would be about 4e-5 to 6e-5, the size of D12. If so, SP10's u is
larger than SP7's, S15 keeps SP7, and the reading may say "rounding-limited"; what the row still shows is whether the
step D14 is of the size of D10 and D12 or of the 4e-4 that separates ours from the printed value. Everything here is
an **estimate** (quadrature; convergence with the basis; rounding scaled from one measurement one basis down).
"""

import argparse
import decimal
import json
import math
import os
import pathlib
import platform
import subprocess
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import sp4_shr_p as sp4  # noqa: E402
import sp6_shr_p_ld as sp6  # noqa: E402
import sp8_shr_p_omega12 as sp8  # noqa: E402
import sp9_shr_p_chunk as sp9  # noqa: E402

ROW = (14, 8, 1500)
N_ROW = 1360
K_PARTS = 6
ROWS_DIR = HERE / "sp10_rows"
PARTS_DIR = ROWS_DIR / "parts"
VALUE_FILE = HERE / "sp10_value.json"
OUTPUT_FILE = HERE / "sp10_value_output.txt"
SP8_ROW = sp8.ROW                           # (12, 8, 1500)
SP8_ROWS = sp8.ROWS_DIR
SP8_VALUE_FILE = sp8.VALUE_FILE
SP9_FILE = sp9.READING_FILE
SP7_FILE = sp8.SP7_FILE
SP7_ROWS = sp8.SP7_ROWS
SP7_ROW = sp8.SP7_ROW                       # (10, 8, 1500)
SP4_ROWS = sp8.SP4_ROWS
SQ1_FILE = sp8.SQ1_FILE
OMEGA8_ROWS = sp8.OMEGA8_ROWS               # (8, 8, 1500), (8, 10, 1500)
OMEGA8_FACTOR = sp8.OMEGA8_FACTOR           # 2
MODEL_EPS = sp6.NOISE_EPS_LD                # 1e-16, the model's per-component size
LIMITED_FRACTION = 0.5                      # the reading: rounding term >= |D14| / 2 is "rounding-limited"
TOL_NORM, TOL_C3, TOL_C4, TOL_D2, TOL_SHARE = sp8.TOL_NORM, sp8.TOL_C3, sp8.TOL_C4, sp8.TOL_D2, sp8.TOL_SHARE
TOL_REPRO, TOL_ORTHO_TERM = sp8.TOL_REPRO, sp8.TOL_ORTHO_TERM
TOL_SP9_MODEL = 1e-12                       # check (9): SP9's model_scaled redone, relative
SP8_CHECKS = sp9.SP8_CHECKS
SP9_CHECKS = ("1_parts", "2_norm", "3_same_state_and_points", "4_c3_c4", "5_sp8", "6_components")
SP7_N_CHECKS = 9
FORMS, OTHER_FORMS = sp6.FORMS, sp6.OTHER_FORMS


def part_file(part, of=K_PARTS, d=PARTS_DIR):
    return sp6.part_file(*ROW, part, of, d)


def row_file(d=ROWS_DIR):
    return sp6.row_file(*ROW, d=d)


def checks_file(d=ROWS_DIR):
    return pathlib.Path(d) / ("omega%d_n%d_chunk%d_checks.json" % ROW)


def load_json(f):
    f = pathlib.Path(f)
    return json.loads(f.read_text()) if f.exists() else None


def host_info():
    """Where a part ran: CPU model, platform, numpy, Python and the repository's commit (recorded, not used)."""
    cpu = None
    try:
        for line in pathlib.Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                cpu = line.split(":", 1)[1].strip()
                break
    except OSError:
        pass
    try:
        commit = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True,
                                timeout=30).stdout.strip() or None
    except (OSError, subprocess.SubprocessError):
        commit = None
    return {"cpu": cpu or platform.processor() or None, "platform": platform.platform(), "numpy": np.__version__,
            "python": platform.python_version(), "commit": commit, "cpu_count": os.cpu_count()}


def sq1_check(sq1, sp4_rows):
    """SP6's check (8) on SQ1's file, as SP8's apply_rule has it (its lines, unchanged). Returns (ok, 2^3P entry)."""
    q = sq1.get("states", {}).get("2^3P", {})
    stp = q.get("steps", {})
    corr = q.get("correction")
    s_dbl = sp4_rows[SP7_ROW]["forms"]["both"]["value"]
    ok = (sq1.get("rule") == "SQ1" and sq1.get("all_guards_pass") is True and q.get("value_rule") == "SP5"
          and q.get("value_row") == str(SP7_ROW) and q.get("s_v") == s_dbl and corr is not None
          and all(k in stp for k in ("D8", "d10", "d12"))
          and abs(corr - (stp["D8"] + stp["d10"] + stp["d12"])) <= sp6.TOL_SQ1_CORRECTION
          and "order_term" in q.get("u_parts", {}))
    return bool(ok), q


def earlier_check(sp8_row, sp8_val, sp9r, sp7, sp7_row):
    """Check (9): SP8's value file, SP9's reading file and SP7's file are the committed results (docstring)."""
    s_12 = sp8_row["forms"]["both"]["value"]
    s_10 = sp7_row["forms"]["both"]["value"]
    sc = sp8_val.get("checks", {})
    ok8 = (sp8_val.get("rule") == "SP8" and sp8_val.get("value") is None and set(sc) == set(SP8_CHECKS)
           and sc.get("7_steps_fall") is False and all(v for k, v in sc.items() if k != "7_steps_fall")
           and sp8_val.get("s_12") == s_12 and sp8_val.get("s_10") == s_10
           and sp8_val.get("D12") == s_12 - s_10
           and (sp8_row["omega"], sp8_row["quadrature_n"], sp8_row["chunk"]) == SP8_ROW)
    comp = sp9r.get("components", {})
    rho = sp9r.get("rho")
    have9 = isinstance(rho, float) and all(isinstance(comp.get(k, {}).get("rms_rel"), float) for k in ("Af", "Bf"))
    ok9 = False
    if have9:
        bare12 = max(abs(x) for x in sp8_row["noise_changes_both"])
        redo = bare12 * rho / (math.sqrt(2) * MODEL_EPS)
        ok9 = (sp9r.get("rule") == "SP9" and sp9r.get("reading") == "A" and set(sp9r.get("checks", {})) == set(SP9_CHECKS)
               and all(sp9r["checks"].values()) and rho == max(comp["Af"]["rms_rel"], comp["Bf"]["rms_rel"])
               and sp9r.get("s_sp8") == s_12 and isinstance(sp9r.get("model_scaled"), float)
               and abs(sp9r["model_scaled"] - redo) <= TOL_SP9_MODEL * redo)
    ok7 = (sp7.get("rule") == "SP7" and sp7.get("value") is not None and len(sp7.get("checks", {})) == SP7_N_CHECKS
           and all(sp7.get("checks", {}).values()) and sp7.get("s_LD") == s_10
           and (sp7_row["omega"], sp7_row["quadrature_n"], sp7_row["chunk"]) == SP7_ROW
           and sp7_row.get("noise_ld") is True and sp7.get("u") is not None)
    return bool(ok8 and ok9 and ok7), {"SP8": bool(ok8), "SP9": bool(ok9), "SP7": bool(ok7)}


def reading(rounding_14, d14):
    """The reading fixed in the docstring: "rounding-limited" if the new row's rounding term is >= |D14| / 2."""
    return "rounding-limited" if rounding_14 >= LIMITED_FRACTION * abs(d14) else "basis step"


def apply_rule(row, chk, sp8_row, sp8_val, sp9r, sp7, sp7_row, sp4_rows, sq1, hosts=None):
    """Rule SP10 on its row and second pass, SP8's committed row and value file, SP9's reading file, SP7's file and
    committed row, SP4's committed double rows ({(Omega, n, chunk): row}) and SQ1's file. hosts: the host records of
    the six parts (None if a part has none). Returns a dict with the checks, and the value and u if all pass."""
    checks, notes = {}, []
    if row is None or chk is None:
        return {"value": None, "checks": {"row_present": False}, "notes": ["missing row or second pass %s" % (ROW,)]}
    if (sp8_row is None or sp8_val is None or sp9r is None or sp7 is None or sp7_row is None or sq1 is None
            or sp4_rows is None or any(sp4_rows.get(k) is None for k in OMEGA8_ROWS + (SP7_ROW,))):
        return {"value": None, "checks": {"inputs_present": False},
                "notes": ["missing SP8's row or value file, SP9's reading, SP7's file or row, SP4's rows or SQ1's file"]}
    s_14 = row["forms"]["both"]["value"]
    s_12 = sp8_row["forms"]["both"]["value"]
    s_10 = sp7_row["forms"]["both"]["value"]
    s_8 = sp4_rows[OMEGA8_ROWS[0]]["forms"]["both"]["value"]
    # (1) parts
    pp = row.get("sp6_parts", {})
    hosts_ok = hosts is not None and len(hosts) == K_PARTS and all(isinstance(h, dict) and h for h in hosts)
    checks["1_parts"] = bool(pp.get("of") == K_PARTS and str(pp.get("check", "")).startswith("parts 0..")
                             and pp.get("E_parts") == row["E"] and pp.get("N_parts") == row["N"]
                             and row.get("arithmetic") == "longdouble" and row.get("noise_ld") is True
                             and (row["omega"], row["quadrature_n"], row["chunk"]) == ROW and row["N"] == N_ROW
                             and chk.get("N") == row["N"] and chk.get("E") == row["E"]
                             and chk.get("E_parts") == row["E"] and chk.get("N_parts") == row["N"]
                             and (chk.get("omega"), chk.get("quadrature_n"), chk.get("chunk")) == ROW
                             and str(chk.get("parts_check", "")).startswith("parts 0..")
                             and chk.get("mantissa_bits") == [64] and hosts_ok)
    # (2) norm
    checks["2_norm"] = bool(abs(row["norm_ratio"] - 1) <= TOL_NORM)
    # (3) the second pass reproduces the row; the energy falls
    c3 = True
    for name, a_, b_ in (("both smooth", chk["both_smooth"], row["forms"]["both"]["smooth"]),
                         ("<H_R>", chk["H_R"], float(row["H_R"])), ("<H_R'>", chk["H_R_prime"], float(row["H_R_prime"]))):
        rel = (a_ - b_) / abs(b_)
        notes.append("check 3: second pass minus row, %s: %+.2e relative (at most %.0e)" % (name, rel, TOL_REPRO))
        c3 = c3 and abs(rel) <= TOL_REPRO
    e_falls = decimal.Decimal(row["E"]) < decimal.Decimal(sp8_row["E"])
    notes.append("check 3: E(14) - E(12) = %+.3e" % float(decimal.Decimal(row["E"]) - decimal.Decimal(sp8_row["E"])))
    checks["3_second_pass_and_energy"] = bool(c3 and e_falls)
    # (4) C3 and C4
    checks["4_c3_c4"] = bool(row["checkC3_rel"] <= TOL_C3 and abs(row["checkC4_gPq_rel"]) <= TOL_C4
                             and abs(row["checkC4_gPU_rel"]) <= TOL_C4 and abs(row["checkC4_lap_rel"]) <= TOL_C4)
    # (5) D2 in exact form; the orthogonality term
    d2_rel = chk["checkD2_exact_dev"] / chk["checkD2_exact_scale"]
    notes.append("check 5: D2 in exact form %+.2e of its scale (at most %.0e); orthogonality term %.2e (at most %.0e)"
                 % (d2_rel, TOL_D2, chk["ortho_term"], TOL_ORTHO_TERM))
    notes.append("recorded, not checks: D2 as trial_row forms it %+.2e of its scale; largest |x^T S c_j / s| over "
                 "trial_row's columns %.2e" % (row["checkD2_dev"] / row["checkD2_scale"], row["ortho_check"]))
    checks["5_d2_exact_ortho"] = bool(abs(chk["checkD2_exact_dev"]) <= TOL_D2 * chk["checkD2_exact_scale"]
                                      and chk["ortho_term"] <= TOL_ORTHO_TERM)
    # (7) the steps fall
    d10, d12, d14 = s_10 - s_8, s_12 - s_10, s_14 - s_12
    r = abs(d14) / abs(d12)
    notes.append("check 7: D10 = %+.3e, D12 = s_12 - s_10 = %+.3e, D14 = s_14 - s_12 = %+.3e, r = |D14|/|D12| = %.3f"
                 % (d10, d12, d14, r))
    checks["7_steps_fall"] = bool(abs(d14) < abs(d12))
    # (8) SQ1's file
    c8, q = sq1_check(sq1, sp4_rows)
    checks["8_sq1"] = c8
    # (9) SP8's, SP9's and SP7's files
    c9, which = earlier_check(sp8_row, sp8_val, sp9r, sp7, sp7_row)
    checks["9_earlier_rules"] = c9
    if not (c8 and c9):
        return {"value": None, "checks": checks, "earlier": which,
                "notes": notes + ["SQ1's, SP8's, SP9's or SP7's file does not pass its check"]}
    corr = q["correction"]
    value = s_14 + corr
    bare = max(abs(x) for x in row["noise_changes_both"])
    rho = sp9r["rho"]
    scale = rho / (math.sqrt(2) * MODEL_EPS)
    rounding_14 = bare * scale
    half_asym = 0.5 * abs(row["forms"]["both"]["asymmetry"])
    omega8 = max(abs(x) for k in OMEGA8_ROWS for x in sp4_rows[k]["noise_changes_both"])
    tail = abs(d14) * r / (1 - r) if r < 1 else math.inf
    parts = {"omega_term": max(2 * abs(d14), tail), "order_term_sq1": q["u_parts"]["order_term"],
             "rounding_14": rounding_14, "rounding_12": sp9r["model_scaled"], "omega8_rounding": OMEGA8_FACTOR * omega8,
             "ortho_term": chk["ortho_term"], "half_asymmetry": half_asym}
    # (6) shares
    checks["6_noise_asymmetry"] = bool(bare < TOL_SHARE * abs(value) and half_asym < TOL_SHARE * abs(value))
    out = {"checks": checks, "notes": notes, "u_parts": parts, "s_14": s_14, "s_12": s_12, "s_10": s_10, "s_8": s_8,
           "D10": d10, "D12": d12, "D14": d14, "r": r, "geometric_tail": tail, "sq1_correction": corr,
           "bare_model": bare, "rho_sp9": rho, "model_scale": scale, "reading": reading(rounding_14, d14),
           "sp7_value": sp7["value"], "sp7_u": sp7["u"]}
    if all(checks.values()):
        out["value"] = value
        out["u"] = sum(parts.values())
    else:
        out["value"] = None
    return out


def load_hosts(of=K_PARTS, parts_dir=PARTS_DIR):
    files = [sp6.part_file(*ROW, k, of, parts_dir) for k in range(of)]
    if not all(f.exists() for f in files):
        return None
    return [json.loads(f.read_text()).get("host") for f in files]


def value(rows_dir=ROWS_DIR, sp8_rows=SP8_ROWS, sp8_value_file=SP8_VALUE_FILE, sp9_file=SP9_FILE, sp7_file=SP7_FILE,
          sp7_rows=SP7_ROWS, sp4_dir=SP4_ROWS, sq1_file=SQ1_FILE, write=True, value_file=VALUE_FILE,
          output_file=OUTPUT_FILE):
    row = load_json(row_file(rows_dir))
    chk = load_json(checks_file(rows_dir))
    sp8_row = load_json(sp6.row_file(*SP8_ROW, d=sp8_rows))
    sp8_val = load_json(sp8_value_file)
    sp9r = load_json(sp9_file)
    sp7 = load_json(sp7_file)
    sp7_row = load_json(sp6.row_file(*SP7_ROW, d=sp7_rows))
    sp4_rows = {k: load_json(sp4.row_file(*k, d=sp4_dir)) for k in OMEGA8_ROWS + (SP7_ROW,)}
    sq1 = load_json(sq1_file)
    hosts = load_hosts(K_PARTS, pathlib.Path(rows_dir) / "parts")
    res = apply_rule(row, chk, sp8_row, sp8_val, sp9r, sp7, sp7_row, sp4_rows, sq1, hosts=hosts)
    res["rule"] = "SP10"
    lines = ["W5: S_HR of 2^3P by rule SP10 (helium/w5/sp10_shr_p_omega14.py): SP8's long-double row at Omega = 14, "
             "a third basis step; estimates; no printed number here", ""]
    if "row_present" in res["checks"] or "inputs_present" in res["checks"]:
        lines += res["notes"]
    else:
        lines.append("forms: Omega = 14 (this rule), Omega = 12 (SP8's row), change")
        for f in FORMS:
            a_, b_ = row["forms"][f]["value"], sp8_row["forms"][f]["value"]
            lines.append(f"  {f:<14s} {a_:.12f}  {b_:.12f}  {a_ - b_:+.3e}")
        for f in OTHER_FORMS:
            a_, b_ = float(row[f]), float(sp8_row[f])
            lines.append(f"  {f:<14s} {a_:.12f}  {b_:.12f}  {a_ - b_:+.3e}")
        lines += ["", f"checks of the row: norm - 1 {row['norm_ratio'] - 1:+.1e}, C3 {row['checkC3_rel']:.1e}, C4 "
                  f"{row['checkC4_gPq_rel']:+.1e} {row['checkC4_gPU_rel']:+.1e} {row['checkC4_lap_rel']:+.1e}",
                  "noise changes (both, at 1e-16, the factor in long double): ["
                  + ", ".join(f"{x:+.2e}" for x in row["noise_changes_both"])
                  + f"]; parts {row['sp6_parts']['seconds_parts']} s; second pass {chk.get('seconds')} s",
                  "second pass, a_j = x^T S c_j / s: " + ", ".join(f"{k} {v:+.1e}" for k, v in chk["alphas"].items()),
                  ""]
        lines += res["notes"] + [""]
        lines.append("checks: " + ", ".join(f"{k} {'pass' if ok else 'FAIL'}" for k, ok in res["checks"].items()))
        if "reading" in res:
            lines.append(f"rounding: bare model {res['bare_model']:.3e} x rho {res['rho_sp9']:.3e} / (sqrt 2 x 1e-16) = "
                         f"{res['u_parts']['rounding_14']:.3e} against |D14| / 2 = {abs(res['D14']) / 2:.3e}: "
                         f"reading '{res['reading']}'")
        lines.append("")
        if res["value"] is None:
            lines.append("S_HR(2^3P): no value (a check failed; rule SP10 gives no value and is not changed)")
        else:
            lines.append(f"S_HR(2^3P) = {res['value']:.9f}, u = {res['u']:.2e} (rule SP10; estimate)")
            lines.append(f"  = s_14 {res['s_14']:.12f} + SQ1's correction {res['sq1_correction']:+.6e}")
            lines.append("  u parts: " + ", ".join(f"{k} {v_:.2e}" for k, v_ in res["u_parts"].items()))
            d = res["value"] - res["sp7_value"]
            res["minus_sp7"] = d
            lines.append(f"  SP10 - SP7 = {d:+.2e} (u: SP10 {res['u']:.2e}, SP7 {res['sp7_u']:.2e}; sum "
                         f"{res['u'] + res['sp7_u']:.2e})")
    if write:
        pathlib.Path(value_file).write_text(json.dumps(res, indent=1, default=str) + "\n")
        pathlib.Path(output_file).write_text("\n".join(lines) + "\n")
    return res, lines


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=("part", "combine", "checks", "value"))
    ap.add_argument("--part", type=int)
    ap.add_argument("--of", type=int, default=K_PARTS)
    ap.add_argument("--outdir", help="rows folder (default sp10_rows/); parts go to its parts/ subfolder")
    a = ap.parse_args()
    omega, n, chunk = ROW
    rows_dir = ROWS_DIR if a.outdir is None else pathlib.Path(a.outdir)
    parts_dir = rows_dir / "parts"
    if a.what == "value":                  # with --outdir, the value files go to that folder too
        files = {} if a.outdir is None else {"value_file": rows_dir / VALUE_FILE.name,
                                             "output_file": rows_dir / OUTPUT_FILE.name}
        print("\n".join(value(rows_dir=rows_dir, **files)[1]))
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
        res["label"] = ("rule SP10's part of its row (sp10_shr_p_omega14.py): sp6_shr_p_ld.run_part unchanged, "
                        "vectors_free_ld over this part's chunks; each long-double vector as [hi, lo] with hi + lo "
                        "exact; host: where it ran")
        out.write_text(json.dumps(res) + "\n")
        print(out, res["seconds"], "s")
        return
    rows_dir.mkdir(parents=True, exist_ok=True)
    if a.what == "checks":
        res = sp8.run_checks(omega, n, chunk, a.of, parts_dir)
        res["label"] = ("rule SP10's second pass (sp10_shr_p_omega14.py): SP8's run_checks unchanged on SP10's six "
                        "parts: check D2 in exact form, the orthogonality of each column, the 'both' smooth part, "
                        "<H_R> and <H_R'>")
        checks_file(rows_dir).write_text(json.dumps(res, indent=1) + "\n")
        print(json.dumps({k: res[k] for k in ("N", "ortho_term", "checkD2_exact_dev", "checkD2_exact_scale",
                                              "seconds")}))
        return
    row = sp6.combine(omega, n, chunk, a.of, parts_dir=parts_dir, noise_ld=True)
    row["label"] = ("rule SP10's row (sp10_shr_p_omega14.py): S_HR of 2^3P in run 47's forms at Omega = 14, "
                    "basis-function sums in long double (SP6's code), from " + str(a.of) + " parts; the noise "
                    "factor formed in long double (SP7's)")
    row_file(rows_dir).write_text(json.dumps(row, indent=1) + "\n")
    print(json.dumps({k: row[k] for k in ("omega", "quadrature_n", "N", "norm_ratio", "checkC3_rel", "seconds")}))


if __name__ == "__main__":
    main()
