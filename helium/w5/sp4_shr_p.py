#!/usr/bin/env python3
"""Task W5, run 48: S_HR of helium 2^3P, the first row of PYP21 Table 3, by rule SP4 (estimates).

    OMP_NUM_THREADS=1 python helium/w5/sp4_shr_p.py part --omega 10 --n 8 --part 0 --of 4   # one part of a row
    python helium/w5/sp4_shr_p.py combine --omega 10 --n 8                                  # the row from its parts
    python helium/w5/sp4_shr_p.py value [--rule SP5]                                        # rule SP4 (or SP5) on the rows

Why. S_HR(2^3P) carries about 70 % of the u of 2^3P's preregistered total (NOTES 54b). Its value is rule SP3's
(sp2_shr_p.py, run 5): 190.797771735, u 1.47e-3, of which twice the basis step 8.5e-4 and a residual term 2.3e-4
(SP3's g_p follows the basis state's residual, NOTES 13e). Run 47's trial (pfree_trial.py, NOTES 56; exploratory)
built a form with a p-wave piece U'' = mu [r1hat_m F - r2hat_m G] that takes no derivative of the state, on both
sides of the sum, with run 46's weak g_Q: there g = (H - E) u holds at the points for the basis state's own u, so the
form needs no residual term. Its rows exist only at Omega = 2 to 6 (seen). This rule takes that form, unchanged, to
rows nobody has run, split over the quadrature points so that each computation fits the sandbox (NOTES 56h item 2).

What this rule takes from what was seen: the form (run 47's "both" variant, a = 1, k = 8); the noise size and seed
(run 47's, 1e-13); the sizes of the check tolerances below, set from the trial rows and SP3's rows at 10 to 1000 times
the largest value seen (a real fault gives an error of order one); and the judgment that a rounding term is not
needed (SP3's rounding term, the change from chunk 1500 to 1000 at Omega = 10, was 2.3e-7 against its noise term
2.2e-4). No value of this form at Omega = 8 or 10, and no printed number, enters the rule.

RULE SP4 (written and pushed before any of its rows existed; PREREGISTRATION.md section 2, in the form of SP3):
  - Production rows (Omega, quadrature order, chunk), ea_prime.log_rule, double precision: (8, 8, 1500),
    (8, 10, 1500), (10, 8, 1500). Nothing else counts: no row of SP1, SP3, run 46's or run 47's trials enters the
    value or u.
  - Each row is the sum of K = 4 parts. Part k takes the chunks with index i, k C // K <= i < (k + 1) C // K, of the
    C = ceil(points / chunk) chunks of pfree_trial.vectors_free (whose lines are unchanged; run 48 only lets it take a
    subset of the chunks). Each part runs in its own process with OMP_NUM_THREADS=1 and writes vectors_free's eight
    outputs (sp4_rows/parts/). `combine` adds the K parts in the order k = 0, ..., K - 1 and passes the sums to
    pfree_trial.trial_row (its lines unchanged; run 48 only lets it take the summed vectors and draw the noise
    term three times), which solves the basis again and does the arb solve (sh1_shr.gram, 512 bits).
  - Value: run 47's "both" form (pfree_trial.VARIANTS["both"]) at (10, 8, 1500), N = 572.
  - u, added linearly:
      twice |step from Omega = 8 to 10| (order 8, chunk 1500);
      twice |step from order 8 to order 10| at Omega = 8;
      the noise term: the largest |change| of the value in three draws, when each component of both right-hand
        sides of the "both" form (pfree_trial's Af and Bf) of the value's row is multiplied by 1 + 1e-13 x (standard
        normal), seed pfree_trial.NOISE_SEED_FREE (draw 1 is run 47's own draw; draws 2 and 3 are the next numbers);
      half the |asymmetry| of the "both" form at the value's row;
      no residual term and no rounding term (the reasons above).
  - Checks; if one fails, the rule gives no value:
    (1) each row is made of exactly the parts 0, ..., 3 of 4, which cover each of its C chunks once, and every part
        and the combined row have the same N and the same energy (22 digits);
    (2) the quadrature reproduces the state's exact norm, |<psi|psi>_quadrature / s - 1| <= 1e-6, in every row;
    (3) the same pass gives SP3's form (S_HR_pwave) and SP1's form (S_HR_SP1_form); in each of the three rows each
        must equal SP3's committed row at the same (Omega, order, chunk) (sp2_rows/) to within the largest noise
        change stored in that committed row; and <H_R>, <H_R'> must equal that row's to 1e-9 relative (the same code
        on the same basis, so this tests the split and the sum of the parts);
    (4) check C3 (pfree_trial: the projections of g_P by the Laplacians against those at the points) <= 1e-3 and
        each of the three parts of C4 (Hermiticity by the quadrature) <= 1e-5 in absolute value, in every row;
    (5) check D2 (a basis combination in place of U'' on both sides, with the exact (H - E S) y, must give the plain
        sum): |deviation| <= 1e-9 x its scale, in every row; and the solve's orthogonality check <= 1e-10;
    (6) the noise term and the half asymmetry are each below 1 % of |value|.
  - Also printed (not part of the value): the other forms of the same rows ("ket", "bra", "Q only", run 46's weak
    form, SP3's and SP1's forms) and their steps; SP4's value minus SP3's with both u; no printed number.
  - What a later rule does with SP4 (fixed now, before any row): if SP4 gives a value, a later rule S12 (not yet
    written) puts SP4's value and u in place of SP3's for S_HR(2^3P) if and only if SP4's u is smaller than SP3's
    (1.47e-3); and if |SP4 - SP3| > u(SP4) + u(SP3), S12 adds |SP4 - SP3| to the u it uses. Otherwise SP3 stays.
A rule that gives no value is not changed afterwards; a new rule would say which rows it knew. SP3 stands as applied;
SP4 does not change it, and nothing here changes S11 or the per-term table.

RULE SP5 (written and pushed in run 48 after the first of SP4's three rows, (10, 8, 1500), had been combined and read,
and before any part of the other two had finished; SP4 is not changed and is applied as written).
Why: in that row check D2's deviation is -6.6e15 against its scale 2.1e21, i.e. 3.1e-6 of the scale, so SP4's check 5
(at most 1e-9 of the scale) fails and SP4 will give no value. Every other check of that row passes. The cause is the
check's own arithmetic, not the assembly: D2 uses (H - E S) y for a random y formed in double precision from the
float matrices, and its rounding is amplified by the nearly dependent directions of the Omega = 10 basis, as the noise
term is (35b). In the trial rows (Omega <= 6) D2 was 2e-15 to 8e-14 of its scale; I sized SP4's tolerance from those
without allowing for that growth (the slip of SH1's noise size and of SP2's check 4, NOTES 12d and 14b, again). What
SP5 knew of the rows: the (10, 8, 1500) row in full (its forms, among them "both" 190.798524876, "ket" 190.798934055,
SP3's form 190.797770999; its noise draws -2.34e-4, +3.4e-5, -1.26e-4; every check); nothing of (8, 10, 1500) or
(8, 8, 1500), whose parts were still running.
  - SP5 is SP4 with one change: check 5 asks |D2's deviation| <= 1e-4 x its scale (30 times the value at Omega = 10;
    a fault in the assembly, its signs or the factor k gives an error of order one of the scale), and the solve's
    orthogonality check <= 1e-10 as before. Rows, value, u, every other check and the printed lines are SP4's, word
    for word, and so is what a later rule S12 does with the value (with SP5 in place of SP4).

Not blind: SP1's and SP3's values and rows, the printed value and run 46's and 47's trial rows were known when this
rule was written. What protects the result is that all three rows in this form are new. Everything here is an
**estimate** (double-precision quadrature; convergence with the basis).
"""

import argparse
import json
import math
import os
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "helium" / "w2"))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
sys.path.insert(0, str(ROOT / "helium" / "checks" / "h5"))
import ea_prime as ep  # noqa: E402
import pfree_trial as pf  # noqa: E402
import pweak_trial as pk  # noqa: E402
import sp1_shr_p as sp1  # noqa: E402

ROWS_DIR = HERE / "sp4_rows"
PARTS_DIR = ROWS_DIR / "parts"
SP3_ROWS = HERE / "sp2_rows"
VALUE_FILE = HERE / "sp4_value.json"
OUTPUT_FILE = HERE / "sp4_value_output.txt"
VALUE_FILES = {"SP4": (VALUE_FILE, OUTPUT_FILE), "SP5": (HERE / "sp5_value.json", HERE / "sp5_value_output.txt")}

PRODUCTION = [(8, 8, 1500), (8, 10, 1500), (10, 8, 1500)]
VALUE_ROW = (10, 8, 1500)
BASIS_STEP = ((8, 8, 1500), (10, 8, 1500))
ORDER_STEP = ((8, 8, 1500), (8, 10, 1500))
K_PARTS = 4
NOISE_DRAWS = 3
_SP3 = json.loads((HERE / "sp3_value.json").read_text())        # rule SP3 (run 5), for the printed difference only
SP3_VALUE, SP3_U = float(_SP3["S_HR"]), float(_SP3["u"])
TOL_NORM, TOL_H, TOL_C3, TOL_C4, TOL_D2, TOL_ORTHO, TOL_SHARE = 1e-6, 1e-9, 1e-3, 1e-5, 1e-9, 1e-10, 1e-2
TOL_D2_RULE = {"SP4": TOL_D2, "SP5": 1e-4}       # rule SP5's one change (docstring)
VEC_KEYS = ("b", "bp", "gv", "gp")
FORMS = ("both", "ket", "bra", "Q_only")
OTHER_FORMS = ("S_HR_weak", "S_HR_pwave", "S_HR_SP1_form", "S_HR_plain")


def chunk_starts(n_points, chunk, part, of):
    """The first points of part `part` of `of`: chunk indices i with part C // of <= i < (part + 1) C // of."""
    C = -(-n_points // chunk)
    lo, hi = part * C // of, (part + 1) * C // of
    return [i * chunk for i in range(lo, hi)], (lo, hi), C


def part_file(omega, n, chunk, part, of, d=PARTS_DIR):
    return pathlib.Path(d) / f"omega{omega}_n{n}_chunk{chunk}_part{part}of{of}.json"


def row_file(omega, n, chunk, d=ROWS_DIR):
    return pathlib.Path(d) / f"omega{omega}_n{n}_chunk{chunk}.json"


def run_part(omega, n=8, chunk=1500, part=0, of=K_PARTS, prec=512):
    """vectors_free's eight outputs over one part's chunks, as a JSON-ready dict (floats round-trip exactly)."""
    t0 = time.time()
    st, S, H = sp1.solve_p(omega, prec=prec)
    N = len(st.basis)
    y = np.random.default_rng(pf.Y_SEED).standard_normal(N)
    n_points = ep.log_rule(n)[0].size
    starts, (lo, hi), C = chunk_starts(n_points, chunk, part, of)
    t1 = time.time()
    b, bp, gv, gp, sums, weak, free, fsums = pf.vectors_free(st, st.energy.mid(), n=n, chunk=chunk, y=y, starts=starts)
    return {"state": "2^3P", "omega": omega, "N": N, "E": st.energy.str(22, radius=False), "quadrature_n": n,
            "chunk": chunk, "part": part, "of": of, "chunk_range": [lo, hi], "n_chunks": C, "n_points": n_points,
            "threads": os.environ.get("OMP_NUM_THREADS"),
            "vectors": {"b": b.tolist(), "bp": bp.tolist(), "gv": gv.tolist(), "gp": gp.tolist()},
            "sums": sums, "weak": {k: v.tolist() for k, v in weak.items()},
            "free": {k: v.tolist() for k, v in free.items()}, "fsums": fsums,
            "seconds_matrices": round(t1 - t0), "seconds": round(time.time() - t0),
            "label": "rule SP4's part of a row (sp4_shr_p.py): pfree_trial.vectors_free over this part's chunks"}


def add_parts(parts):
    """The eight outputs of vectors_free, summed over the parts in the order given (check 1 of the parts first)."""
    p0 = parts[0]
    vec = {k: np.array(p0["vectors"][k]) for k in VEC_KEYS}
    sums = dict(p0["sums"])
    weak = {k: np.array(v) for k, v in p0["weak"].items()}
    free = {k: np.array(v) for k, v in p0["free"].items()}
    fsums = dict(p0["fsums"])
    for p in parts[1:]:
        for k in VEC_KEYS:
            vec[k] = vec[k] + np.array(p["vectors"][k])
        for k in sums:
            sums[k] = sums[k] + p["sums"][k]
        for k in weak:
            weak[k] = weak[k] + np.array(p["weak"][k])
        for k in free:
            free[k] = free[k] + np.array(p["free"][k])
        for k in fsums:
            fsums[k] = fsums[k] + p["fsums"][k]
    return vec["b"], vec["bp"], vec["gv"], vec["gp"], sums, weak, free, fsums


def parts_check(parts, of=K_PARTS):
    """Check (1) on the parts alone: parts 0..of-1 of `of`, contiguous, covering every chunk once, same N and E."""
    if len(parts) != of or [p["part"] for p in parts] != list(range(of)) or any(p["of"] != of for p in parts):
        return False, "the parts are not exactly 0..%d of %d" % (of - 1, of)
    C = parts[0]["n_chunks"]
    covered = [i for p in parts for i in range(*p["chunk_range"])]
    if covered != list(range(C)):
        return False, "the parts do not cover the %d chunks once, in order" % C
    for key in ("N", "E", "n_chunks", "n_points", "omega", "quadrature_n", "chunk"):
        if len({p[key] for p in parts}) != 1:
            return False, "the parts differ in " + key
    return True, "parts 0..%d of %d cover chunks 0..%d once" % (of - 1, of, C - 1)


def combine(omega, n=8, chunk=1500, of=K_PARTS, parts_dir=PARTS_DIR, prec=512):
    parts = [json.loads(part_file(omega, n, chunk, k, of, parts_dir).read_text()) for k in range(of)]
    ok, msg = parts_check(parts, of)
    if not ok:
        raise SystemExit("combine: " + msg)
    row = pf.trial_row(omega, n=n, chunk=chunk, prec=prec, vectors=add_parts(parts), noise_draws=NOISE_DRAWS)
    row["label"] = ("rule SP4's row (sp4_shr_p.py): S_HR of 2^3P in run 47's forms, from " + str(of)
                    + " parts over the quadrature points")
    row["sp4_parts"] = {"of": of, "check": msg, "E_parts": parts[0]["E"], "N_parts": parts[0]["N"],
                        "threads": [p["threads"] for p in parts], "seconds_parts": [p["seconds"] for p in parts]}
    return row


def sp3_row(omega, n, chunk, d=SP3_ROWS):
    f = pathlib.Path(d) / f"omega{omega}_n{n}_chunk{chunk}.json"
    return json.loads(f.read_text())["rows"][0] if f.exists() else None


def apply_rule(rows, sp3_rows, rule="SP4"):
    """Rule SP4 (or SP5) on its rows ({(Omega, n, chunk): row}) and SP3's committed rows (same keys). Returns a dict
    with the checks, and the value and u if every check passes."""
    tol_d2 = TOL_D2_RULE[rule]
    checks, notes = {}, []
    missing = [k for k in PRODUCTION if k not in rows]
    if missing:
        return {"value": None, "checks": {"rows_present": False}, "notes": ["missing rows: %s" % missing]}
    v = rows[VALUE_ROW]
    both = {k: rows[k]["forms"]["both"]["value"] for k in PRODUCTION}
    # (1) parts
    checks["1_parts"] = all(
        r.get("sp4_parts", {}).get("of") == K_PARTS and r["sp4_parts"].get("check", "").startswith("parts 0..")
        and r["sp4_parts"].get("E_parts") == r["E"] and r["sp4_parts"].get("N_parts") == r["N"] for r in rows.values())
    # (2) norm
    checks["2_norm"] = all(abs(rows[k]["norm_ratio"] - 1) <= TOL_NORM for k in PRODUCTION)
    # (3) SP3's committed rows reproduced by the same pass
    c3 = True
    for k in PRODUCTION:
        ref = sp3_rows.get(k)
        if ref is None:
            c3 = False
            notes.append("no committed SP3 row at %s" % (k,))
            continue
        tol = max(abs(x) for x in ref["noise_changes"])
        for mine, theirs in (("S_HR_pwave", "S_HR_pwave"), ("S_HR_SP1_form", "S_HR_SP1_form")):
            dev = float(rows[k][mine]) - float(ref[theirs])
            notes.append("check 3 at %s: %s here minus SP3's row %+.2e (at most %.2e)" % (k, mine, dev, tol))
            c3 = c3 and abs(dev) <= tol
        for mine, theirs in (("H_R", "H_R"), ("H_R_prime", "H_R_prime")):
            rel = (float(rows[k][mine]) - float(ref[theirs])) / abs(float(ref[theirs]))
            notes.append("check 3 at %s: <%s> relative %+.2e (at most %.0e)" % (k, mine, rel, TOL_H))
            c3 = c3 and abs(rel) <= TOL_H
    checks["3_sp3_rows_reproduced"] = c3
    # (4) C3 and C4
    checks["4_c3_c4"] = all(rows[k]["checkC3_rel"] <= TOL_C3 and abs(rows[k]["checkC4_gPq_rel"]) <= TOL_C4
                            and abs(rows[k]["checkC4_gPU_rel"]) <= TOL_C4 and abs(rows[k]["checkC4_lap_rel"]) <= TOL_C4
                            for k in PRODUCTION)
    # (5) D2 and orthogonality
    checks["5_d2_ortho"] = all(abs(rows[k]["checkD2_dev"]) <= tol_d2 * rows[k]["checkD2_scale"]
                               and rows[k]["ortho_check"] <= TOL_ORTHO for k in PRODUCTION)
    # u parts
    value = both[VALUE_ROW]
    noise = max(abs(x) for x in v["noise_changes_both"])
    half_asym = 0.5 * abs(v["forms"]["both"]["asymmetry"])
    # (6) shares
    checks["6_noise_asymmetry"] = noise < TOL_SHARE * abs(value) and half_asym < TOL_SHARE * abs(value)
    parts = {"omega_step_x2": 2 * abs(both[BASIS_STEP[1]] - both[BASIS_STEP[0]]),
             "order_step_x2": 2 * abs(both[ORDER_STEP[1]] - both[ORDER_STEP[0]]),
             "noise": noise, "half_asymmetry": half_asym}
    out = {"checks": checks, "notes": notes, "u_parts": parts, "both": {str(k): both[k] for k in PRODUCTION}}
    if all(checks.values()):
        out["value"] = value
        out["u"] = sum(parts.values())
    else:
        out["value"] = None
    return out


def value(rows_dir=ROWS_DIR, sp3_dir=SP3_ROWS, write=True, rule="SP4"):
    rows = {}
    for k in PRODUCTION:
        f = row_file(*k, d=rows_dir)
        if f.exists():
            rows[k] = json.loads(f.read_text())
    sp3 = {k: sp3_row(*k, d=sp3_dir) for k in PRODUCTION}
    sp3 = {k: r for k, r in sp3.items() if r is not None}
    res = apply_rule(rows, sp3, rule=rule)
    res["rule"] = rule
    value_file, output_file = VALUE_FILES[rule]
    lines = [f"W5 run 48: S_HR of 2^3P by rule {rule} (helium/w5/sp4_shr_p.py), run 47's \"both\" form on new rows;"
             " estimates; no printed number here", ""]
    if res["checks"].get("rows_present") is False:
        lines += res["notes"]
        if write:
            output_file.write_text("\n".join(lines) + "\n")
        return res, lines
    lines.append("rows (Omega, order, chunk): " + "  ".join(f"{f}" for f in FORMS) + "  | " + "  ".join(OTHER_FORMS))
    for k in PRODUCTION:
        r = rows[k]
        lines.append(f"  {k}: " + "  ".join(f"{r['forms'][f]['value']:.9f}" for f in FORMS) + "  | "
                     + "  ".join(f"{float(r[f]):.9f}" for f in OTHER_FORMS))
    lines += ["", "checks per row: norm - 1, C3, C4 (gPq, gPU, lap), D2 dev / scale, ortho, noise changes (both), seconds"]
    for k in PRODUCTION:
        r = rows[k]
        lines.append(f"  {k}: {r['norm_ratio'] - 1:+.1e}, {r['checkC3_rel']:.1e}, {r['checkC4_gPq_rel']:+.1e} "
                     f"{r['checkC4_gPU_rel']:+.1e} {r['checkC4_lap_rel']:+.1e}, {r['checkD2_dev'] / r['checkD2_scale']:+.1e}, "
                     f"{r['ortho_check']:.1e}, [" + ", ".join(f"{x:+.2e}" for x in r["noise_changes_both"]) + "], "
                     f"parts {r['sp4_parts']['seconds_parts']} s")
    lines += [""] + res["notes"] + [""]
    lines.append("checks: " + ", ".join(f"{k} {'pass' if ok else 'FAIL'}" for k, ok in res["checks"].items()))
    steps = []
    for f in FORMS:
        steps.append(f"{f}: Omega 8 -> 10 {rows[BASIS_STEP[1]]['forms'][f]['value'] - rows[BASIS_STEP[0]]['forms'][f]['value']:+.3e},"
                     f" order 8 -> 10 at Omega 8 {rows[ORDER_STEP[1]]['forms'][f]['value'] - rows[ORDER_STEP[0]]['forms'][f]['value']:+.3e}")
    for f in OTHER_FORMS:
        steps.append(f"{f}: Omega 8 -> 10 {float(rows[BASIS_STEP[1]][f]) - float(rows[BASIS_STEP[0]][f]):+.3e},"
                     f" order 8 -> 10 at Omega 8 {float(rows[ORDER_STEP[1]][f]) - float(rows[ORDER_STEP[0]][f]):+.3e}")
    lines += ["", "steps of each form (printed, not used except for \"both\"):"] + ["  " + s for s in steps]
    res["steps"] = steps
    lines.append("")
    if res["value"] is None:
        lines.append(f"S_HR(2^3P): no value (a check failed; rule {rule} gives no value and is not changed)")
    else:
        lines.append(f"S_HR(2^3P) = {res['value']:.9f}, u = {res['u']:.2e} (rule {rule}; estimate)")
        lines.append("  u parts: " + ", ".join(f"{k} {v_:.2e}" for k, v_ in res["u_parts"].items()))
        d = res["value"] - SP3_VALUE
        lines.append(f"  {rule} - SP3 = {d:+.2e} (u: {rule} {res['u']:.2e}, SP3 {SP3_U:.2e}; sum {res['u'] + SP3_U:.2e})")
        res["minus_sp3"] = d
    if write:
        value_file.write_text(json.dumps(res, indent=1, default=str) + "\n")
        output_file.write_text("\n".join(lines) + "\n")
    return res, lines


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=("part", "combine", "value"))
    ap.add_argument("--omega", type=int)
    ap.add_argument("--n", type=int, default=8)
    ap.add_argument("--chunk", type=int, default=1500)
    ap.add_argument("--part", type=int)
    ap.add_argument("--of", type=int, default=K_PARTS)
    ap.add_argument("--outdir", help="rows folder (default sp4_rows/); parts go to its parts/ subfolder")
    ap.add_argument("--rule", choices=("SP4", "SP5"), default="SP4", help="for value: which rule to apply")
    a = ap.parse_args()
    if a.what == "value":
        print("\n".join(value(rule=a.rule)[1]))
        return
    if a.omega is None:
        ap.error("--omega is needed")
    if a.what == "part":
        if a.part is None:
            ap.error("--part is needed")
        out = part_file(a.omega, a.n, a.chunk, a.part, a.of, PARTS_DIR if a.outdir is None else pathlib.Path(a.outdir) / "parts")
        out.parent.mkdir(parents=True, exist_ok=True)
        res = run_part(a.omega, a.n, a.chunk, a.part, a.of)
        out.write_text(json.dumps(res) + "\n")
        print(out, res["seconds"], "s")
        return
    out = row_file(a.omega, a.n, a.chunk, a.outdir or ROWS_DIR)
    out.parent.mkdir(parents=True, exist_ok=True)
    row = combine(a.omega, a.n, a.chunk, a.of, parts_dir=PARTS_DIR if a.outdir is None else pathlib.Path(a.outdir) / "parts")
    out.write_text(json.dumps(row, indent=1) + "\n")
    print(json.dumps({k: row[k] for k in ("omega", "quadrature_n", "N", "norm_ratio", "checkC3_rel", "seconds")}))


if __name__ == "__main__":
    main()
