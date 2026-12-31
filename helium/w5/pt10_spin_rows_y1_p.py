#!/usr/bin/env python3
"""Task W5, run 76: rule PT10, the 3P^o (Q_B) and 1P^o (Q_C) spin rows of PYP21 Table 3 for helium 2^3P by rule
PT1's transformed sum at (Omega, order) = (12, 10), formed anew in four parts, with check D's test vector y = Y1 of
rule PT9 for each family (every number from it is an **estimate**).

    OMP_NUM_THREADS=2 python helium/w5/pt10_spin_rows_y1_p.py vectors            # check D's two y, formed once
    OMP_NUM_THREADS=1 python helium/w5/pt10_spin_rows_y1_p.py part --index K     # part K of 4, K = 0..3
    OMP_NUM_THREADS=2 python helium/w5/pt10_spin_rows_y1_p.py merge              # the production row
    python helium/w5/pt10_spin_rows_y1_p.py value                                # rule PT10, applied once

Why. PT1's check D (pt_transformed_p.py) tests the identity "transformed sum = plain sum" with u = B y. With PT1's y
(standard normal, seed 20261230, the same for both families) it blocked PT1's two rows at Omega = 12 three times
(PT2, PT4, PT7). PT5 traced the gap to rounding of the vector sy, PT7 found that this y makes the check's scale
2.3e27 against rows of order 1e-2, and PT8 and PT9 measured, from the exact matrices only, check D's gap for other
test vectors under two rounding models. PT9's reading RF gives Y1, PT1's y with each component divided by
sqrt(S_mm) (unit weight per basis function) and scaled so that the check's corrections have the rows' size,
'marginal' for both families (its error limit 4.1 and 3.3 times PT5's measured level under M1, about 30 times
under M2), and it is the only candidate (NOTES 84c, 84d). Only a row formed with that y shows whether the code's
own rounding passes. If every check passes, PT1's two rows get one state basis further (PT4's candidate u of the
3P^o row is 6.3e-5 against PT1's 1.29e-4, the largest piece of u(S_spin(2^3P))).

What is computed. Rule PT4's row, formed anew: pt_transformed_p.row with PT1's settings (quadrature
ea_prime.log_rule, double precision, chunk 1500, noise size 1e-13 with seed 20261231, check B on) at (12, 10),
its quadrature split by pt_split_p.py into the four parts k = 0..3 (the chunks c with c mod 4 = k), merged by
pt_split_p.merged_row (PT1's row() on the summed sums). The one change: check D's y. pt_transformed_p.
quadrature_sums takes it as an optional input ys = {family: y} (run 76); without it, its code path is PT1's,
unchanged (tested bit for bit). pt_split_p.run_part passes ys through, and merge_sums requires each family's y to be
the same in every part, as it did for PT1's one y. Check D's numbers are formed by PT1's assemble_variant,
unchanged except that it reads the family's own y. Nothing else in the row depends on y: the rows, the noise
terms, the asymmetries and checks A, B, C and the norm are formed from sums that do not contain y, so on the same
CPU type and code they repeat PT4's committed sums (information below, not a check).

The vectors (formed once by `vectors`, committed before any part, in pt10_rows/pt10_vectors.json): per family
(B: 3P^o, C: 1P^o), y = lam_PT9 x Y1, Y1_m = y0_m / sqrt(S_mm), y0 PT1's y (numpy default_rng(20261230), N
standard normals), S the family's exact overlap matrix at Omega = 12 in 512 bits (B: sp1.solve_p's S; C:
singlet_p.build_components_p_sigma(basis, +1)'s S), lam_PT9 the scale factor PT9 committed for Y1 of that family
(pt9_checkd_ladder.json: (2/(3 s)) lam^2 |Y1 . sy*| = max_cd |T_plain_cd|, PT8's definition, from PT4's
committed sums and the exact matrices), each component rounded to the nearest double. The identity holds for any
y; the rounding of y to doubles changes nothing, because the quadrature and check D's exact part use the same
doubles.

RULE PT10 (written and pushed before any of its parts; PREREGISTRATION.md section 2; PT4's form):
  - Production row (Omega, order), fixed now; nothing else counts: (12, 10), formed from exactly the four parts
    k = 0, 1, 2, 3 of 4 (one process and one thread each; they may run at once), each run once with the committed
    vectors, then merged once (one process, two threads). Each part and the merged row are committed as produced,
    with the host, the thread count, the peak memory and the time. The parts may run in different runs and on
    different hosts. PT1's committed rows (8, 8) and (10, 8) and PT3's committed row (10, 10) are read through
    their rules' loaders, not rerun. PT2's row (12, 8) is printed as information only, as in PT4.
  - Value of each row, u, and checks (7) to (9): rule PT4's, unchanged (pt4.variant_value and PT4's choice of
    variant and check (9)): the transformed row at (12, 10) of the variant with the smaller u ('nuclear' for 1P^o);
    u = the basis term (largest of 2|D12|, the geometric tail and the power tail through Omega = 8, 10, 12, with
    D12 = V(12, 10) - V(10, 10) and D10 = V(10, 8) - V(8, 8)) + the quadrature term (the larger of PT1's and
    2|q10|) + the noise term + half the asymmetry, all at (12, 10).
  - Checks; if any of (1) to (6) fails, the rule gives no value for either row; (7) to (9) as in PT4:
    (1) to (5): PT1's checks (1) to (5) (pt1_spin_rows_p.global_checks, unchanged) on the production row: the norm
        to 1e-6; check A to 1e-12; check B to 1e-10; check C to 1e-4; check D with y = Y1: s_g equal to
        3 (H - E S) y to 1e-4 of its largest component, and the transformed sum equal to the plain sum to 1e-3 of
        the forms' scale, for both families and both variants. Check D's limits are PT1's, unchanged;
    (6a), (6b), (6c), (6e): PT4's (pt4.input_checks, unchanged): PT1's file and rows, PT3's file and row, and the
        plain sum continues PT1's plain sequence;
    (6d) PT4's (6d) with rule PT10's parts: PT1's chunk, noise size and check B setting, the state 2^3P,
        Omega = 12, order 10, more basis functions than PT3's row; the parts are exactly parts 0 to 3 of 4 of this
        rule, one thread each, with the row's N and energy string; their chunks cover the rule's 2,840 chunks
        (4,259,960 points) once each; the row's record of the parts is theirs;
    (6f) the vectors: pt10_vectors.json is this rule's, for Omega = 12 with the row's N and energy string; its lam
        per family equal pt9_checkd_ladder.json's Y1 lam exactly; PT9's checks all pass and its RF gives Y1 'fits'
        or 'marginal' for both families; every part's sums hold each family's y equal, component by component, to
        the file's, and no part holds PT1's single y.
    A rule that gives no value is not changed afterwards.
  - As information (no part of any value, u or check): check D's two numbers and check C at (12, 10) beside PT4's
    (PT1's y, the same points, this CPU type) and PT7's (chunks of 1000, another CPU), and their ratios; PT9's
    median gaps for Y1 under M1 at PT5's eps* of each family, on PT9's fitted power law (the forecast's anchor);
    for each part, the largest relative difference of its sums that do not contain y from PT4's committed part
    with the same index; the rows' change from PT4's candidates.
  - Use: PT10 changes no total or table itself. If it gives a value for a row, a later rule, pushed before its
    values, may put PT10's value and u in place of PT1's for that row in the 2^3P assembly (S_spin: the 3P^o (Q_B)
    and 1P^o (Q_C) rows, each counted once, as rule S11 put PT1's there), and the per-term table may then list
    PT10's rows. If PT10 gives no value for a row, PT1's stays the one in use.
  - Forecast, written now and not part of the rule (Y1 is only 'marginal', so failure is allowed for): the vectors
    in 4 to 8 minutes; each part in 20 to 35 minutes (the fast test set may run beside them) and under 2.5 GB; the
    merge in 8 to 15 minutes and under 3 GB. Check D's s_g part below 1e-6 for both families (PT4's: 5.2e-8).
    Check D's gap: on PT9's M1 power law at each family's own eps*, about 2e-5 (3P^o) and 9e-5 (1P^o); the draws
    spread over a factor of about 20, and the code's rounding with Y1 is not measured, so the forecast is a gap
    between 1e-6 and 5e-4 for both families, check D passing, with a chance of about one in three that it fails for
    at least one family. Every other check passes. The sums that do not contain y equal PT4's committed sums
    exactly (this runner is an AMD EPYC 9V74, as PT4's parts were); so the rows equal PT4's candidates: 'full' 3P^o
    -0.015992641179 (u 6.29e-5, 'full' the variant with the smaller u), 'nuclear' 3P^o -0.015539258112 (u
    5.66e-4; check (9) passes), 1P^o -0.057030349120 (u 3.32e-7).

Not blind. Known when this rule was written: PT1's to PT9's rows, values, u, check numbers and outputs, among them
PT4's committed parts and row at (12, 10) with PT1's y (so the rows, u and every check except check D's numbers
are foreseen, above), PT7's row, PT8's and PT9's draws, fits and readings; the printed rows and M3's reading. No
quadrature with Y1 (or any y other than PT1's) had been run before this rule was pushed. Before the push the rule's
code ran end to end only on a small test basis (tests/test_w5_pt10.py), and the vectors file was formed by
`vectors` (it holds no quadrature number).
"""

import argparse
import hashlib
import json
import os
import pathlib
import resource
import sys
import time

import flint
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ps3_fo_rows_p as ps3  # noqa: E402  (rule PS3: the host record, unchanged)
import pt1_spin_rows_p as pt1  # noqa: E402  (rule PT1: its settings and checks (1) to (5), unchanged)
import pt4_spin_rows_omega12_n10_p as pt4  # noqa: E402  (rule PT4: value, u, checks (6) to (9), unchanged)
import pt_split_p as split  # noqa: E402  (the split tool of run 68; ys passed through since run 76)
import pt_transformed_p as pt  # noqa: E402  (PT1's code; check D's y as an input since run 76)

VALUE_ROW = pt4.VALUE_ROW  # (12, 10)
K_PARTS = pt4.K_PARTS  # 4
N_POINTS = pt4.N_POINTS
N_CHUNKS = pt4.N_CHUNKS
LABELS = pt1.LABELS
FAM_OF = {"3Po": "B", "1Po": "C"}
PREC = 512
ROWS_DIR = HERE / "pt10_rows"
PARTS_DIR = ROWS_DIR / "parts"
VECTORS_FILE = ROWS_DIR / "pt10_vectors.json"
VALUE_FILE = HERE / "pt10_value.json"
OUTPUT_FILE = HERE / "pt10_value_output.txt"
PT9_JSON = HERE / "pt9_checkd_ladder.json"
PT4_PARTS_DIR = pt4.PARTS_DIR
PT7_ROW = HERE / "pt7_rows" / "pt7_O12_n10_c1000.json"


def row_file(directory=ROWS_DIR):
    return pathlib.Path(directory) / f"pt10_O{VALUE_ROW[0]}_n{VALUE_ROW[1]}.json"


def part_file(index, directory=PARTS_DIR):
    return pathlib.Path(directory) / f"pt10_O{VALUE_ROW[0]}_n{VALUE_ROW[1]}_part{index}of{K_PARTS}.json"


def pt9_lams(pt9=None):
    """PT9's committed scale factors of Y1, per family label, and whether PT9 makes Y1 a candidate."""
    d = json.loads(PT9_JSON.read_text()) if pt9 is None else pt9
    lams = {lab: d["families"][lab]["vectors"]["Y1"]["lam"] for lab in LABELS}
    ok = (d.get("rule") == "PT9" and d.get("all_checks_pass") is True and d.get("readings_formed") is True
          and all(d["readings"]["families"][lab]["RF"]["Y1"] in ("fits", "marginal") for lab in LABELS))
    return lams, bool(ok)


def pt1_y(N):
    """PT1's check-D y: N standard normals from numpy's default_rng(pt_transformed_p.Y_SEED), as quadrature_sums."""
    return np.random.default_rng(pt.Y_SEED).standard_normal(N)


def y1_vectors(st, S, Ss, lams, prec=PREC):
    """{family: lam x Y1} in doubles: Y1_m = y0_m / sqrt(S_mm) with the family's exact S (B: S, C: Ss) in prec bits."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        N = len(st.basis)
        y0 = pt1_y(N)
        out = {}
        for lab in LABELS:
            fam = FAM_OF[lab]
            Sa = flint.arb_mat(S if fam == "B" else Ss)
            lam = flint.arb(lams[lab])
            out[fam] = np.array([float((flint.arb(float(y0[m])) / Sa[m, m].sqrt() * lam).mid()) for m in range(N)])
    finally:
        flint.ctx.prec = old
    return out


def digest(v):
    return hashlib.sha256(np.asarray(v, dtype=float).tobytes()).hexdigest()


def form_vectors(omega=VALUE_ROW[0], prec=PREC, lams=None, log=print):
    """The state at omega, the two exact overlap matrices, and PT10's two y (with their record)."""
    t0 = time.time()
    lams = pt9_lams()[0] if lams is None else lams
    st, S, H = pt.sp1.solve_p(omega, prec=prec)
    t1 = time.time()
    Ss, Ts, Vs, Ws = pt.singlet_p.build_components_p_sigma(st.basis, 1)
    t2 = time.time()
    ys = y1_vectors(st, S, Ss, lams, prec=prec)
    log(f"vectors: state {round(t1 - t0)} s, singlet matrices {round(t2 - t1)} s, y {round(time.time() - t2)} s")
    return {"rule": "PT10", "what": "check D's y per family: lam_PT9 x PT1's y / sqrt(S_mm)", "omega": omega,
            "N": len(st.basis), "E": st.energy.str(22, radius=False), "prec": prec, "y_seed": pt.Y_SEED,
            "lam": {FAM_OF[lab]: lams[lab] for lab in LABELS}, "y": {f: [float(x) for x in v] for f, v in ys.items()},
            "sha256": {f: digest(v) for f, v in ys.items()},
            "seconds": round(time.time() - t0), "seconds_state": round(t1 - t0), "seconds_singlet": round(t2 - t1)}


def run_vectors(path=VECTORS_FILE, log=print):
    if path.exists():
        raise SystemExit(f"{path} exists: rule PT10's vectors are formed once")
    path.parent.mkdir(parents=True, exist_ok=True)
    host = ps3.host_record()
    data = form_vectors(log=log)
    data["host"] = host
    data["threads"] = os.environ.get("OMP_NUM_THREADS")
    data["peak_rss_kB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    path.write_text(json.dumps(data, indent=1) + "\n")
    return path


def load_vectors(path=VECTORS_FILE):
    if not path.exists():
        raise SystemExit(f"missing {path.name}: rule PT10's parts need its vectors")
    d = json.loads(path.read_text())
    if d.get("rule") != "PT10" or d.get("omega") != VALUE_ROW[0]:
        raise SystemExit(f"{path.name} is not rule PT10's vectors file")
    return d


def run_part(index, directory=PARTS_DIR, vectors=None, log=print):
    """Part `index` of rule PT10's row: pt_split_p.run_part with the committed vectors, one thread."""
    if not (isinstance(index, int) and 0 <= index < K_PARTS):
        raise SystemExit(f"part {index} is not a part 0 to {K_PARTS - 1} of rule PT10")
    if os.environ.get("OMP_NUM_THREADS") != "1":
        raise SystemExit("rule PT10's parts run with OMP_NUM_THREADS=1")
    f = part_file(index, directory)
    if f.exists():
        raise SystemExit(f"{f} exists: rule PT10's parts are never rerun")
    vec = load_vectors() if vectors is None else vectors
    f.parent.mkdir(parents=True, exist_ok=True)
    ys = {fam: np.array(v, dtype=float) for fam, v in vec["y"].items()}
    st = pt.sp1.solve_p(VALUE_ROW[0], prec=PREC)[0]
    if len(st.basis) != vec["N"] or st.energy.str(22, radius=False) != vec["E"]:
        raise SystemExit("the part's state is not the vectors file's state")
    data = split.run_part(VALUE_ROW[0], VALUE_ROW[1], K_PARTS, index, log=log, ys=ys, state=st)
    data["rule"] = "PT10"
    data["vectors_sha256"] = vec["sha256"]
    f.write_text(json.dumps(data, indent=1, default=float) + "\n")
    return f


def load_parts(directory=PARTS_DIR):
    parts = []
    for k in range(K_PARTS):
        f = part_file(k, directory)
        if not f.exists():
            raise SystemExit(f"missing part {f.name}: rule PT10's row cannot be formed")
        d = json.loads(f.read_text())
        if d.get("rule") != "PT10" or d.get("index") != k or d.get("parts") != K_PARTS:
            raise SystemExit(f"{f.name} is not part {k} of {K_PARTS} of rule PT10")
        parts.append(d)
    return parts


def run_merge(rows_dir=ROWS_DIR, parts_dir=PARTS_DIR, log=print):
    """The production row from the four parts: pt_split_p.merged_row, with two threads."""
    if os.environ.get("OMP_NUM_THREADS") != "2":
        raise SystemExit("rule PT10's merge runs with OMP_NUM_THREADS=2")
    f = row_file(rows_dir)
    if f.exists():
        raise SystemExit(f"{f} exists: rule PT10's row is never re-formed")
    parts = load_parts(parts_dir)
    host = ps3.host_record()
    data = split.merged_row(parts, log=log)  # PT1's row code on the merged sums
    data["rule"] = "PT10"
    data["host"] = host
    data["threads"] = os.environ.get("OMP_NUM_THREADS")
    data["peak_rss_kB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    f.write_text(json.dumps(data, indent=1, default=float) + "\n")
    return f


def load_rows(directory=ROWS_DIR):
    f = row_file(directory)
    if not f.exists():
        raise SystemExit(f"missing production row {f.name}: rule PT10 gives no value")
    d = json.loads(f.read_text())
    if (d["omega"], d["quadrature_n"]) != VALUE_ROW or d.get("rule") != "PT10":
        raise SystemExit(f"{f.name} is not the production row {VALUE_ROW} of rule PT10")
    return {VALUE_ROW: d}


def split_check(new, parts):
    """Check (6d)'s part on the parts (PT4's split_check with the rule name PT10): (passed, detail)."""
    renamed = [dict(p, rule="PT4") if p.get("rule") == "PT10" else dict(p, rule="not PT10") for p in parts]
    return pt4.split_check(new, renamed)


def vectors_check(vec, parts, pt9=None):
    """Check (6f): (passed, detail)."""
    lams, ok9 = pt9_lams(pt9)
    ok = (vec.get("rule") == "PT10" and vec.get("omega") == VALUE_ROW[0] and ok9
          and all(vec["lam"][FAM_OF[lab]] == lams[lab] for lab in LABELS))
    ok = ok and all(p.get("N") == vec["N"] and p.get("E") == vec["E"] for p in parts)
    n_equal = 0
    for p in parts:
        acc = split.decode(p["sums"])
        if "y" in acc:
            ok = False
        for fam, v in vec["y"].items():
            yk = acc.get((fam, "y"))
            if yk is None or not np.array_equal(yk, np.array(v, dtype=float)):
                ok = False
            else:
                n_equal += 1
    ok = ok and n_equal == 2 * len(parts)
    detail = (f"PT9's lam {[vec['lam'][f] for f in ('B', 'C')]}, PT9's checks pass and RF(Y1) a candidate: {ok9}; "
              f"{n_equal} of {2 * len(parts)} part vectors equal the file's")
    return bool(ok), detail


def sums_against_pt4(parts, pt4_dir=PT4_PARTS_DIR):
    """Information: per part, the largest relative difference of the sums without y from PT4's part (same index)."""
    out = []
    for p in sorted(parts, key=lambda q: q["index"]):
        f = pt4.part_file(p["index"], pt4_dir)
        if not f.exists():
            out.append(None)
            continue
        a = split.decode(p["sums"])
        b = split.decode(json.loads(f.read_text())["sums"])
        worst, n = 0.0, 0
        for k, v in b.items():
            if k == "y" or k == "seconds" or (isinstance(k, tuple) and (k[1] in ("y", "s_gy", "s_gy_kin", "psi_y",
                                                                               "gyy", "ay"))):
                continue
            w = a[k]
            va, vb = np.atleast_1d(np.asarray(w, dtype=float)), np.atleast_1d(np.asarray(v, dtype=float))
            scale = float(np.max(np.abs(vb))) if vb.size else 0.0
            d = float(np.max(np.abs(va - vb))) if vb.size else 0.0
            worst = max(worst, d / scale if scale > 0 else d)
            n += 1
        out.append({"index": p["index"], "keys": n, "max_rel_diff": worst})
    return out


def pt9_forecast(pt9=None):
    """Information: PT9's M1 median gap of Y1 at each family's own PT5 eps*, on PT9's fitted power law."""
    d = json.loads(PT9_JSON.read_text()) if pt9 is None else pt9
    pt5_res = json.loads((HERE / "pt5_checkd_split.json").read_text())
    out = {}
    for lab in LABELS:
        m1 = d["families"][lab]["vectors"]["Y1"]["models"]["M1"]["fit"]
        p, lim = m1["slope"], m1["eps_lim"]
        e_star = pt5_res["families"][lab]["eps_star"]
        e_star = 1e-16 if e_star == "below 1e-16" else (1e-13 if e_star == "above 1e-13" else float(e_star))
        out[lab] = {"eps_star": e_star, "slope": p, "eps_lim": lim, "median_gap": 1e-3 * (e_star / lim) ** p}
    return out


def check_d_information(new, pt4_row=None, pt7_row=None):
    """Check D's two numbers and check C at (12, 10): this row, PT4's (PT1's y) and PT7's (information only)."""
    pt4_row = json.loads(pt4.row_file().read_text()) if pt4_row is None else pt4_row
    if pt7_row is None and PT7_ROW.exists():
        pt7_row = json.loads(PT7_ROW.read_text())
    out = {}
    for lab in LABELS:
        rec = {}
        for name, d in (("PT10", new), ("PT4", pt4_row), ("PT7", pt7_row)):
            if d is None:
                continue
            f = d["forms"]["full"][lab]
            rec[name] = {"checkD_T_rel": f["checkD_T_rel"], "checkD_sg_dev": f["checkD_sg_dev"],
                         "checkC_rel": f["checkC_rel"]}
        rec["ratio_T_PT10_PT4"] = rec["PT10"]["checkD_T_rel"] / rec["PT4"]["checkD_T_rel"]
        out[lab] = rec
    return out


def apply_rule(rows, parts, vec, pt1_value, pt1_rows, pt3_reading, pt3_rows, pt2_rows, pt9=None, pt4_row=None,
               pt7_row=None, pt4_parts_dir=PT4_PARTS_DIR):
    """Rule PT10 on its row, parts and vectors and on PT1's and PT3's committed files. Returns (result, text)."""
    new = rows[VALUE_ROW]
    checks = pt1.global_checks({VALUE_ROW: new})
    checks.pop("(6) check E")  # needs a PS1 row at the same basis and order; replaced by (6a) to (6f)
    c6 = pt4.input_checks(new, parts, pt1_value, pt1_rows, pt3_reading, pt3_rows)
    ok_d = (new["chunk"] == pt1.CHUNK and new["noise_eps"] == pt1.NOISE_EPS and new["check_b"] is True
            and new["state"] == "2^3P" and new["omega"] == VALUE_ROW[0] and new["quadrature_n"] == VALUE_ROW[1]
            and new["N"] > pt3_rows[pt4.PT3_ROW]["N"])
    ok_s, det_s = split_check(new, parts)
    c6["(6d) settings and parts"] = (bool(ok_d and ok_s), f"chunk {new['chunk']}, noise {new['noise_eps']}, check B "
                                                          f"{new['check_b']}, N {new['N']}; {det_s}")
    c6["(6f) the vectors"] = vectors_check(vec, parts, pt9)
    checks.update(dict(sorted(c6.items())))
    ok_all = all(p for p, _ in checks.values())
    values = {}
    for lab in LABELS:
        var = {name: pt4.variant_value(new, pt1_rows, pt1_value, pt3_rows, name, lab, pt2_rows)
               for name in pt4.VARIANTS}
        if lab == "1Po":
            chosen, c9 = "nuclear", True
        else:
            have = [n for n in var if var[n]["value"] is not None]
            chosen = min(have, key=lambda n: var[n]["u"]) if have else None
            c9 = True
            if len(have) == 2:
                c9 = abs(var["nuclear"]["value"] - var["full"]["value"]) <= var["nuclear"]["u"] + var["full"]["u"]
        ok = ok_all and chosen is not None and var[chosen]["value"] is not None and c9
        old = pt1_value["rows"][lab]
        values[lab] = {"value": var[chosen]["value"] if ok else None, "u": var[chosen]["u"] if ok else None,
                       "variant": chosen, "check9": bool(c9), "variants": var,
                       "pt1_value": {"value": old["value"], "u": old["u"], "variant": old["variant"]},
                       "change_from_pt1": ({"value": var[chosen]["value"] - old["value"],
                                            "u": var[chosen]["u"] - old["u"]} if ok else None)}
    pt4_row = json.loads(pt4.row_file().read_text()) if pt4_row is None else pt4_row
    info_d = check_d_information(new, pt4_row, pt7_row)
    info_sums = sums_against_pt4(parts, pt4_parts_dir)
    info_f = pt9_forecast(pt9)
    rows_vs_pt4 = {lab: {v: new["rows"][v][lab]["row"] - pt4_row["rows"][v][lab]["row"] for v in pt4.VARIANTS}
                   for lab in LABELS}
    sp = new.get("split", {})
    lines = ["Rule PT10 (W5 run 76): the 3P^o (Q_B) and 1P^o (Q_C) spin rows of 2^3P by PT1's transformed sum at "
             "Omega = 12, quadrature order 10, in four parts, check D's y = PT9's Y1 per family (estimates)", ""]
    lines.append(f"Vectors: lam {vec['lam']}, formed in {vec.get('seconds')} s on {vec.get('host', {}).get('cpu')}")
    lines.append(f"Production row (12, 10): N {new['N']}, merged from {sp.get('parts')} parts of "
                 f"{sp.get('part_seconds')} s (threads {sp.get('part_threads')}, peak "
                 f"{[round(k / 1e6, 2) for k in sp.get('part_peak_rss_kB', [])]} GB); merge {new['seconds']} s "
                 f"(matrices {new['seconds_matrices']} s), threads {new.get('threads')}, peak "
                 f"{new.get('peak_rss_kB', 0) / 1e6:.2f} GB")
    lines.append("Checks:")
    for name, (p, detail) in checks.items():
        lines.append(f"  {name}: {'pass' if p else 'FAIL'} ({detail})")
    lines.append("")
    for lab in LABELS:
        x = values[lab]
        for name, y in x["variants"].items():
            if lab == "1Po" and name == "full":
                continue
            lines.append(f"{lab}, variant '{name}': rows (Omega, order) -> transformed | plain "
                         f"((8,8), (10,8): PT1's; (10,10): PT3's; (12,10): this rule's)")
            for kk in y["rows"]:
                lines.append(f"    ({kk}): {y['rows'][kk]:.12f} | {y['rows_plain'][kk]:.12f}")
            pt_ = "none" if y["power_tail"] is None else f"{y['power_tail']:.2e} (p = {y['p']:.2f})"
            lines.append(f"  D10 = {y['D10']:.3e} (order 8), D12 = {y['D12']:.3e} (order 10; plain "
                         f"{y['D12_plain']:.3e}), rho = {y['rho']:.3f}, power tail {pt_}; checks (7) "
                         f"{'pass' if y['check7'] else 'FAIL'}, (8) {'pass' if y['check8'] else 'FAIL'}")
            parts_u = ", ".join(f"{k} {'none' if v is None else f'{v:.2e}'}" for k, v in y["u_parts"].items())
            cu = "none" if y["candidate_u"] is None else f"{y['candidate_u']:.2e}"
            lines.append(f"  candidate {y['candidate_value']:.12f}, u {cu} ({parts_u}); change from PT4's candidate "
                         f"{rows_vs_pt4[lab][name]:+.3e}")
        verdict = "no value" if x["value"] is None else f"value {x['value']:.12f}, u {x['u']:.2e}"
        lines.append(f"  => {lab}: variant '{x['variant']}', check (9) {'pass' if x['check9'] else 'FAIL'}: {verdict}"
                     f"; PT1's: {x['pt1_value']['value']:.12f}, u {x['pt1_value']['u']:.2e}")
        lines.append("")
    lines.append("As information: check D (transformed = plain gap; s_g part) and check C at (12, 10), variant 'full'")
    for lab, d in info_d.items():
        segs = [f"{k} {d[k]['checkD_T_rel']:.2e}; {d[k]['checkD_sg_dev']:.2e}; C {d[k]['checkC_rel']:.2e}"
                for k in ("PT10", "PT4", "PT7") if k in d]
        lines.append(f"    {lab}: " + " | ".join(segs) + f" | PT10 / PT4: {d['ratio_T_PT10_PT4']:.3g}")
    lines.append("  PT9's M1 power law for Y1 at the family's own eps* (PT5): " + "; ".join(
        f"{lab} eps* {v['eps_star']:.3g}, median gap {v['median_gap']:.2e}" for lab, v in info_f.items()))
    lines.append("  The parts' sums without y against PT4's committed parts (largest relative difference): " + "; ".join(
        "none" if r is None else f"part {r['index']} {r['max_rel_diff']:.1e} ({r['keys']} keys)" for r in info_sums))
    lines.append("")
    lines.append("Every number here is an estimate; no printed value is used or compared here.")
    return {"rule": "PT10", "checks": {k: [bool(p), d] for k, (p, d) in checks.items()}, "rows": values,
            "information_check_D": info_d, "information_sums_vs_pt4": info_sums, "information_pt9_forecast": info_f,
            "rows_minus_pt4": rows_vs_pt4, "row_N": new["N"], "merge_seconds": new["seconds"],
            "part_seconds": sp.get("part_seconds")}, "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("vectors")
    p = sub.add_parser("part")
    p.add_argument("--index", type=int, required=True)
    sub.add_parser("merge")
    sub.add_parser("value")
    args = ap.parse_args(argv)
    if args.cmd == "vectors":
        print(run_vectors())
        return
    if args.cmd == "part":
        print(run_part(args.index))
        return
    if args.cmd == "merge":
        print(run_merge())
        return
    if VALUE_FILE.exists():
        raise SystemExit(f"{VALUE_FILE} exists: rule PT10 is applied once")
    rows = load_rows()
    parts = load_parts()
    vec = load_vectors()
    data, text = apply_rule(rows, parts, vec, *pt4.load_inputs())
    VALUE_FILE.write_text(json.dumps(data, indent=1) + "\n")
    OUTPUT_FILE.write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
