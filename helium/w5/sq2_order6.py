#!/usr/bin/env python3
"""Task W5, run 56: rule SQ2: rows of S_HR(2^3P) at quadrature order 6 at Omega = 8, 10 and 12, which test whether
the quadrature's error changes with the basis by as much as the irregular basis step D12 (estimates; a measurement
and a reading fixed in advance, no value of S_HR).

    OMP_NUM_THREADS=1 python helium/w5/sq2_order6.py part --omega 12 --part 0   # one part of the row (12, 6, 1500)
    OMP_NUM_THREADS=1 python helium/w5/sq2_order6.py combine --omega 12        # the row from its parts
    python helium/w5/sq2_order6.py reading                                      # rule SQ2 on the rows

Why (NOTES 64e, 64h item 2). The "both" values of S_HR(2^3P) at quadrature order 8 are s_8 = 190.798506768 (SP4,
Omega = 8), s_10 = 190.798525837 (SP7, Omega = 10) and s_12 = 190.798485134 (SP8, Omega = 12): the basis steps
D10 = +1.907e-5 and D12 = -4.070e-5 do not fall, and rule SP9 found that the rounding of the long-double sums
explains at most 1/1,500 of D12. The value of every rule since SQ1 adds SQ1's order correction (+9.00e-5, the order
steps 8 -> 10 -> 12 -> 14), measured at Omega = 2 and 8 and assumed at the value's basis. If the quadrature's error
at order 8 changed by about 4e-5 between Omega = 10 and 12, part of D12 would come from the quadrature, not the
basis, and a row at Omega = 14 at order 8 would carry it too. That is untested (NOTES 64e). The direct test, a row
(12, 10, 1500), takes 2,840 chunks, about 3 hours of CPU: more than this run has. Order 6 takes 614 chunks (919,656
points against order 8's 2,180,464), so rows (Omega, 6) fit, and the order step 6 -> 8 at Omega = 2 (+3.36e-3) is
39 times the step 8 -> 10 (+8.57e-5) (NOTES 59b): a coarse quadrature, so a sensitive probe of how its error moves
with the basis.

RULE SQ2 (written and pushed before any of its rows existed):
  - New rows, fixed now: (Omega, quadrature order, chunk) = (8, 6, 1500), (10, 6, 1500) and (12, 6, 1500), run 47's
    forms (pfree_trial), ea_prime.log_rule at order 6, with SP6's long-double code unchanged: sp6_shr_p_ld.run_part
    in K = 1, 2 and 4 parts (one process and one thread each), and sp6_shr_p_ld.combine with SP7's noise factor
    (noise_ld=True; the noise draws are recorded, not used). Nothing else counts as a row of SQ2.
  - Committed rows used, unchanged ("both" form): (2, 6), (2, 8) and (2, 10), run 47's order check
    (pfree_trial_rows/order_check/, double, N = 20); SP4's double rows (8, 8) and (8, 10) (sp4_rows/, N = 330);
    SP7's row (10, 8) (sp7_rows/, long double, N = 572); SP8's row (12, 8) (sp8_rows/, long double, N = 910); and
    SP8's value file for D10 and D12.
  - Measured, for the "both" value (and printed for its smooth and scalar parts):
      delta6(Omega) = s(Omega, 8) - s(Omega, 6), the order step 6 -> 8, at Omega = 2, 8, 10, 12;
      delta8(Omega) = s(Omega, 10) - s(Omega, 8), the order step 8 -> 10, at Omega = 2 and 8 (committed rows);
      q(Omega) = delta8 / delta6 at Omega = 2 and 8, and q = the larger of |q(2)| and |q(8)|;
      Delta12 = delta6(12) - delta6(10) and Delta10 = delta6(10) - delta6(8): how much order 6's error moves
        between the bases;
      X12 = q |Delta12| and X10 = q |Delta10|: the change of order 8's error that the order-6 rows imply between the
        bases, if the order steps keep the ratio q at every basis (an assumption: q(2) against q(8) is its test;
        both are printed).
  - Reading, fixed now, with X12 and SP8's D12 (from SP8's value file):
      (A) X12 <= |D12| / 10: the quadrature does not explain D12; D12 is a basis step, and SQ1's correction carries
          to Omega = 12 at this level. Next: a third basis step (Omega = 14) at order 8, under a rule pushed first.
      (B) X12 >= |D12| / 2: the quadrature's error moves with the basis by about D12; next, the direct test
          (12, 10, 1500) before any Omega = 14 row.
      (C) otherwise: undecided; the direct test (12, 10, 1500) too.
    Printed with it, not part of the reading: |Delta12| against |D12| / 10 without the ratio q (order 6's own
    error, an upper bound for order 8's if the error falls with the order at each basis); X10 against D10.
  - Checks; if one fails, SQ2 gives no reading:
    (1) each new row is made of exactly its parts 0, ..., K - 1 of K (sp4_shr_p.parts_check, in combine), in long
        double with a 64-bit mantissa (each part's record), with SP7's noise factor; it is (Omega, 6, 1500) with the
        N and the 22-digit energy of the committed order-8 row at the same Omega (the same basis and solve);
    (2) norm: |<psi|psi>_quadrature / s - 1| <= 1e-4 for each new row (order 6: the committed (2, 6) row has
        -2.3e-6, order 8 about -9e-9);
    (3) check C3 <= 1e-3 and each of the three parts of check C4 <= 1e-3 in absolute value, for each new row (looser
        than SP6's 1e-5 for C4, because order 6 is coarser: the committed (2, 6) row has 1.9e-5);
    (4) the committed rows are the rows named: (Omega, order, chunk) and N as above, the same 22-digit energy at the
        same Omega; SP7's and SP8's rows in long double with SP7's noise factor; SP8's value file is rule SP8's, with
        s_12, s_10 and D12 = s_12 - s_10 equal to the values in SP8's and SP7's rows, and D10 = s_10 - s_8 with
        s_8 the value in SP4's row (8, 8);
    (5) at Omega = 2 and 8 the order steps fall, |delta8| < |delta6|.
  - SQ2 gives no value of S_HR and changes no rule, total or table. Its reading only says which test comes next.

Not blind, and it cannot be: the committed rows above, D10, D12, SQ1's steps at Omega = 2 (delta6(2) and q(2)) and
the printed value were known. No row at order 6 beyond Omega = 2 had been formed before the push. A reading written
before the rows (not a rule): NOTES 59b found that the order step 8 -> 10 sits mainly in the quadratures of the state
alone (which hardly change with the basis) and changes by 0.4 % between Omega = 2 and 8; if order 6 behaves alike,
delta6 changes by about 1e-5 between Omega = 2 and 8 and less between 10 and 12, which gives reading (A). Everything
here is an **estimate** (quadrature; convergence with the basis).
"""

import argparse
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "helium" / "w2"))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
sys.path.insert(0, str(ROOT / "helium" / "checks" / "h5"))
import sp4_shr_p as sp4  # noqa: E402
import sp6_shr_p_ld as sp6  # noqa: E402
import sp8_shr_p_omega12 as sp8  # noqa: E402

ORDER, CHUNK = 6, 1500
NEW_ROWS = {8: 1, 10: 2, 12: 4}             # Omega: K parts
N_BY_OMEGA = {2: 20, 8: 330, 10: 572, 12: 910}
ROWS_DIR = HERE / "sq2_rows"
PARTS_DIR = ROWS_DIR / "parts"
READING_FILE = HERE / "sq2_reading.json"
OUTPUT_FILE = HERE / "sq2_reading_output.txt"
ORDER_CHECK_DIR = HERE / "pfree_trial_rows" / "order_check"
SP8_VALUE_FILE = sp8.VALUE_FILE
TOL_NORM6, TOL_C3_6, TOL_C4_6 = 1e-4, 1e-3, 1e-3
A_FRACTION, B_FRACTION = 0.1, 0.5
PARTS = ("value", "smooth", "scalar")


def committed_files():
    """(Omega, order) -> the committed row file, as the rule names them."""
    return {(2, 6): ORDER_CHECK_DIR / "omega2_n6_chunk1500.json",
            (2, 8): ORDER_CHECK_DIR / "omega2_n8_chunk1500.json",
            (2, 10): ORDER_CHECK_DIR / "omega2_n10_chunk1500.json",
            (8, 8): sp4.row_file(8, 8, CHUNK),
            (8, 10): sp4.row_file(8, 10, CHUNK),
            (10, 8): sp6.row_file(10, 8, CHUNK, d=sp6.SP7_ROWS_DIR),
            (12, 8): sp8.row_file()}


def part_file(omega, part, d=PARTS_DIR):
    return sp6.part_file(omega, ORDER, CHUNK, part, NEW_ROWS[omega], d)


def row_file(omega, d=ROWS_DIR):
    return sp6.row_file(omega, ORDER, CHUNK, d=d)


def load_json(f):
    f = pathlib.Path(f)
    return json.loads(f.read_text()) if f.exists() else None


def load_parts(omega, parts_dir):
    files = [part_file(omega, k, parts_dir) for k in range(NEW_ROWS[omega])]
    if not all(f.exists() for f in files):
        return None
    return [json.loads(f.read_text()) for f in files]


def both(row, part="value"):
    return row["forms"]["both"][part]


def classify(X, d12):
    if X <= A_FRACTION * abs(d12):
        return "A"
    if X >= B_FRACTION * abs(d12):
        return "B"
    return "C"


READINGS = {
    "A": "(A) the quadrature does not explain D12: D12 is a basis step, and SQ1's correction carries to Omega = 12 at "
         "this level; next, a third basis step (Omega = 14) at order 8, under a rule pushed first",
    "B": "(B) the quadrature's error moves with the basis by about D12: next, the direct test (12, 10, 1500) before "
         "any Omega = 14 row",
    "C": "(C) undecided: next, the direct test (12, 10, 1500) too",
}


def apply_rule(new, old, sp8_val, bits):
    """Rule SQ2 on its new rows ({Omega: row}), the committed rows ({(Omega, order): row}), SP8's value file and the
    long-double mantissa bits recorded by each new row's parts ({Omega: sorted list}). Returns a dict with the
    checks, and the measurement and the reading if every check passes."""
    checks, notes = {}, []
    if (any(new.get(o) is None for o in NEW_ROWS) or any(old.get(k) is None for k in committed_files())
            or sp8_val is None or any(bits.get(o) is None for o in NEW_ROWS)):
        return {"reading": None, "checks": {"inputs_present": False},
                "notes": ["missing a new row or its parts, a committed row or SP8's value file"]}
    c1 = True
    for o, K in NEW_ROWS.items():
        r, ref = new[o], old[(o, 8)]
        pp = r.get("sp6_parts", {})
        c1 = c1 and bool(pp.get("of") == K and str(pp.get("check", "")).startswith("parts 0..")
                         and pp.get("E_parts") == r["E"] and pp.get("N_parts") == r["N"]
                         and r.get("arithmetic") == "longdouble" and r.get("noise_ld") is True
                         and bits[o] == [64] and (r["omega"], r["quadrature_n"], r["chunk"]) == (o, ORDER, CHUNK)
                         and r["N"] == N_BY_OMEGA[o] and r["N"] == ref["N"] and r["E"] == ref["E"])
    checks["1_rows"] = c1
    checks["2_norm"] = all(abs(new[o]["norm_ratio"] - 1) <= TOL_NORM6 for o in NEW_ROWS)
    checks["3_c3_c4"] = all(new[o]["checkC3_rel"] <= TOL_C3_6 and abs(new[o]["checkC4_gPq_rel"]) <= TOL_C4_6
                            and abs(new[o]["checkC4_gPU_rel"]) <= TOL_C4_6 and abs(new[o]["checkC4_lap_rel"]) <= TOL_C4_6
                            for o in NEW_ROWS)
    c4 = all((r["omega"], r["quadrature_n"], r["chunk"]) == (o, n, CHUNK) and r["N"] == N_BY_OMEGA[o]
             for (o, n), r in old.items())
    for o in N_BY_OMEGA:
        c4 = c4 and len({r["E"] for (o2, _), r in old.items() if o2 == o}) == 1
    for k in ((10, 8), (12, 8)):
        c4 = c4 and old[k].get("arithmetic") == "longdouble" and old[k].get("noise_ld") is True
    s8, s10, s12 = both(old[(8, 8)]), both(old[(10, 8)]), both(old[(12, 8)])
    have = all(isinstance(sp8_val.get(k), float) for k in ("s_12", "s_10", "s_8", "D10", "D12"))
    c4 = c4 and bool(have and sp8_val.get("rule") == "SP8" and sp8_val["s_12"] == s12 and sp8_val["s_10"] == s10
                     and sp8_val["s_8"] == s8 and sp8_val["D12"] == s12 - s10 and sp8_val["D10"] == s10 - s8)
    checks["4_committed_rows"] = bool(c4)
    rows = {(o, ORDER): new[o] for o in NEW_ROWS}
    rows.update(old)
    delta6 = {p: {o: both(rows[(o, 8)], p) - both(rows[(o, 6)], p) for o in N_BY_OMEGA} for p in PARTS}
    delta8 = {p: {o: both(rows[(o, 10)], p) - both(rows[(o, 8)], p) for o in (2, 8)} for p in PARTS}
    d6, d8 = delta6["value"], delta8["value"]
    checks["5_order_steps_fall"] = all(abs(d8[o]) < abs(d6[o]) for o in (2, 8))
    out = {"checks": checks, "notes": notes, "delta6": delta6, "delta8": delta8}
    if not all(checks.values()):
        out["reading"] = None
        return out
    qs = {o: d8[o] / d6[o] for o in (2, 8)}
    q = max(abs(qs[2]), abs(qs[8]))
    big12, big10 = d6[12] - d6[10], d6[10] - d6[8]
    d10_, d12_ = sp8_val["D10"], sp8_val["D12"]
    X12, X10 = q * abs(big12), q * abs(big10)
    out.update({"q_by_omega": qs, "q": q, "Delta12": big12, "Delta10": big10, "X12": X12, "X10": X10,
                "D10": d10_, "D12": d12_, "X12_over_D12": X12 / abs(d12_), "X10_over_D10": X10 / abs(d10_),
                "line_A": A_FRACTION * abs(d12_), "line_B": B_FRACTION * abs(d12_),
                "Delta12_over_D12": abs(big12) / abs(d12_)})
    out["reading"] = classify(X12, d12_)
    return out


def reading(rows_dir=ROWS_DIR, sp8_value_file=SP8_VALUE_FILE, write=True, reading_file=READING_FILE,
            output_file=OUTPUT_FILE, committed=None):
    rows_dir = pathlib.Path(rows_dir)
    new = {o: load_json(row_file(o, rows_dir)) for o in NEW_ROWS}
    files = committed_files() if committed is None else committed
    old = {k: load_json(f) for k, f in files.items()}
    sp8_val = load_json(sp8_value_file)
    bits = {}
    for o in NEW_ROWS:
        parts = load_parts(o, rows_dir / "parts")
        bits[o] = None if parts is None else sorted({p["longdouble_mantissa_bits"] for p in parts})
    res = apply_rule(new, old, sp8_val, bits)
    res["rule"] = "SQ2"
    lines = ["W5 run 56: rule SQ2 (helium/w5/sq2_order6.py): rows of S_HR(2^3P) at quadrature order 6 at Omega = 8, "
             "10 and 12, a test of whether the quadrature's error moves with the basis by as much as D12; "
             "estimates; a measurement, no value of S_HR; no printed number here", ""]
    if "inputs_present" in res["checks"]:
        lines += res["notes"]
    else:
        lines.append("'both' value by (Omega, order):")
        for o in sorted(N_BY_OMEGA):
            vals = "  ".join(f"order {n}: {both(r):.12f}" for (o2, n), r in sorted(
                {**{(x, ORDER): new[x] for x in NEW_ROWS}, **old}.items()) if o2 == o)
            lines.append(f"  Omega = {o:2d}: {vals}")
        lines.append("")
        lines.append("new rows: Omega, N, norm - 1, C3, C4 (three parts), noise changes (recorded, not used), "
                     "seconds of the parts and of combine")
        for o in NEW_ROWS:
            r = new[o]
            lines.append(f"  {o:2d}  {r['N']:4d}  {r['norm_ratio'] - 1:+.1e}  {r['checkC3_rel']:.1e}  "
                         f"{r['checkC4_gPq_rel']:+.1e} {r['checkC4_gPU_rel']:+.1e} {r['checkC4_lap_rel']:+.1e}  ["
                         + ", ".join(f"{x:+.2e}" for x in r["noise_changes_both"]) + f"]  "
                         f"{r['sp6_parts']['seconds_parts']} s, {r.get('seconds')} s")
        lines.append("")
        lines.append("order step 6 -> 8, delta6 = s(Omega, 8) - s(Omega, 6), by part of the 'both' form:")
        for p in PARTS:
            lines.append(f"  {p:<7s} " + "  ".join(f"Omega {o}: {res['delta6'][p][o]:+.6e}" for o in sorted(N_BY_OMEGA)))
        lines.append("order step 8 -> 10, delta8 = s(Omega, 10) - s(Omega, 8):")
        for p in PARTS:
            lines.append(f"  {p:<7s} " + "  ".join(f"Omega {o}: {res['delta8'][p][o]:+.6e}" for o in (2, 8)))
        lines += [""] + res["notes"]
        lines.append("checks: " + ", ".join(f"{k} {'pass' if ok else 'FAIL'}" for k, ok in res["checks"].items()))
        lines.append("")
        if res["reading"] is None:
            lines.append("no reading (a check failed; rule SQ2 gives no reading and is not changed)")
        else:
            qs = res["q_by_omega"]
            lines.append(f"q(2) = {qs[2]:+.5f}, q(8) = {qs[8]:+.5f}; q = {res['q']:.5f}")
            lines.append(f"Delta12 = delta6(12) - delta6(10) = {res['Delta12']:+.3e}; Delta10 = delta6(10) - delta6(8) "
                         f"= {res['Delta10']:+.3e}")
            lines.append(f"X12 = q |Delta12| = {res['X12']:.3e} against D12 = {res['D12']:+.3e}: X12/|D12| = "
                         f"{res['X12_over_D12']:.3e} (lines: A at {res['line_A']:.3e}, B at {res['line_B']:.3e})")
            lines.append(f"  printed, not part of the reading: |Delta12| / |D12| = {res['Delta12_over_D12']:.3e} "
                         f"(without q); X10 = {res['X10']:.3e} against D10 = {res['D10']:+.3e}: X10/|D10| = "
                         f"{res['X10_over_D10']:.3e}")
            lines.append("reading: " + READINGS[res["reading"]])
    if write:
        pathlib.Path(reading_file).write_text(json.dumps(res, indent=1, default=str) + "\n")
        pathlib.Path(output_file).write_text("\n".join(lines) + "\n")
    return res, lines


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=("part", "combine", "reading"))
    ap.add_argument("--omega", type=int, choices=sorted(NEW_ROWS))
    ap.add_argument("--part", type=int)
    ap.add_argument("--outdir", help="rows folder (default sq2_rows/); parts go to its parts/ subfolder")
    a = ap.parse_args()
    rows_dir = ROWS_DIR if a.outdir is None else pathlib.Path(a.outdir)
    parts_dir = rows_dir / "parts"
    if a.what == "reading":                # with --outdir, the reading files go to that folder too
        files = {} if a.outdir is None else {"reading_file": rows_dir / READING_FILE.name,
                                             "output_file": rows_dir / OUTPUT_FILE.name}
        print("\n".join(reading(rows_dir=rows_dir, **files)[1]))
        return
    if a.omega is None:
        ap.error("--omega is needed")
    K = NEW_ROWS[a.omega]
    if a.what == "part":
        if a.part is None or not 0 <= a.part < K:
            ap.error("--part 0..%d is needed" % (K - 1))
        out = part_file(a.omega, a.part, parts_dir)
        out.parent.mkdir(parents=True, exist_ok=True)
        res = sp6.run_part(a.omega, ORDER, CHUNK, a.part, K)
        res["label"] = ("rule SQ2's part of a row (sq2_order6.py): sp6_shr_p_ld.run_part unchanged at quadrature "
                        "order 6, vectors_free_ld over this part's chunks; each long-double vector as [hi, lo] with "
                        "hi + lo exact")
        out.write_text(json.dumps(res) + "\n")
        print(out, res["seconds"], "s")
        return
    rows_dir.mkdir(parents=True, exist_ok=True)
    row = sp6.combine(a.omega, ORDER, CHUNK, K, parts_dir=parts_dir, noise_ld=True)
    row["label"] = ("rule SQ2's row (sq2_order6.py): S_HR of 2^3P in run 47's forms at quadrature order 6, "
                    "basis-function sums in long double (SP6's code), from " + str(K) + " part(s); the noise factor "
                    "formed in long double (SP7's)")
    row_file(a.omega, rows_dir).write_text(json.dumps(row, indent=1) + "\n")
    print(json.dumps({k: row[k] for k in ("omega", "quadrature_n", "N", "norm_ratio", "checkC3_rel", "seconds")}))


if __name__ == "__main__":
    main()
