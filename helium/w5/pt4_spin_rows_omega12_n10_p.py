#!/usr/bin/env python3
"""Task W5, run 69: rule PT4, the 3P^o (Q_B) and 1P^o (Q_C) spin rows of PYP21 Table 3 for helium 2^3P by rule
PT1's transformed sum at Omega = 12 with quadrature order 10, formed in four parts (every number from it is an
**estimate**).

    OMP_NUM_THREADS=1 python helium/w5/pt4_spin_rows_omega12_n10_p.py part --index K   # part K of 4, K = 0..3
    OMP_NUM_THREADS=2 python helium/w5/pt4_spin_rows_omega12_n10_p.py merge             # the production row
    python helium/w5/pt4_spin_rows_omega12_n10_p.py value                               # rule PT4, applied once

Why. Rule PT2 (W5 run 67) ran PT1's row code at (Omega, order) = (12, 8) and gave no value: PT1's check D failed
there (the transformed sum with u a basis combination equalled the plain sum to 3.0e-3 of the forms' scale, limit
1e-3). Rule PT3 (run 68) ran the same code at (10, 10): order 10 cut check D's gap at Omega = 10 by 9.4 times and
its s_g part by 64 times, so most of the gap at order 8 is quadrature error (NOTES 77d), and PT1's quadrature term
covers Omega = 10 (PT3's reading 2, (S)). If the order cut the gap at Omega = 12 as at Omega = 10, check D would
pass at (12, 10) (about 3e-4). Only a row at (12, 10) can show it. This rule forms that row and, if its checks
pass, gives PT1's two rows one state basis further, as PT2 meant to. PT1's 3P^o row (u 1.29e-4) is the largest of
the seven pieces of u(S_spin(2^3P)) (4.26e-4, rule S17).

Time. One process at (12, 10) would take about an hour on two threads. A timing probe in this run (4 processes, one
thread each, at once, on this runner, an AMD EPYC 9V74 with 4 logical CPUs: the state at Omega = 12 in 240 to
260 s, peak 1.96 GB; a few chunks of the order-10 rule each; the sums were discarded unread) gave about 1.2 to
1.6 s per chunk, and about 9 s for the chunks whose points all lie near the nuclei (45 of the rule's 2,840
chunks). So each of four parts should take about 25 to 35 minutes, all four at once.

What is computed. Exactly rule PT1's row code (pt_transformed_p.row with PT1's settings: quadrature
ea_prime.log_rule, double precision, chunk 1500, noise size 1e-13 with seed 20261231, check D's y from seed
20261230, check B on), unchanged, at (12, 10), with its quadrature split by pt_split_p.py (run 68, unchanged): part
k of 4 is pt_split_p.run_part(12, 10, 4, k), PT1's quadrature_sums on the whole chunks c with c mod 4 = k; the
merge is pt_split_p.merged_row, PT1's row() on the parts' summed sums. The only difference from one process is the
order in which the chunks' sums are added (pt_split_p's docstring; tested to 5e-15 relative at a small basis).

RULE PT4 (written and pushed before any of its parts; PREREGISTRATION.md section 2; PT1's and PT2's form):
  - Production row (Omega, order), fixed now; nothing else counts: (12, 10), formed from exactly the four parts
    k = 0, 1, 2, 3 of 4 (one process and one thread each; they may run at once), each run once, then merged once
    (one process, two threads). Each part and the merged row are committed as produced, with the host, the thread
    count, the peak memory and the time. The parts may run in different runs and on different hosts. PT1's
    committed rows (8, 8) and (10, 8) and PT3's committed row (10, 10) are read through their rules' loaders, not
    rerun. PT2's row (12, 8) enters no value, u or check (NOTES 76g: no rule may use it); it is printed as
    information only.
  - Value of each row (3P^o, 1P^o): the transformed row at (12, 10) of the variant with the smaller u below (for
    1P^o the variants are the same: 'nuclear' is used, as in PT1); the other variant is recorded with its u.
  - u of each row and variant, added linearly:
      the basis term, the largest of: twice |D12|, D12 = V(12, 10) - V(10, 10) (PT3's row: this step taken at one
        order, 10); the geometric tail |D12| rho/(1 - rho), rho = |D12/D10|, D10 = V(10, 8) - V(8, 8) (PT1's rows:
        this step at order 8, since no row (8, 10) exists); and, when D10 and D12 have the same sign, the power
        tail |c| 12^-p of V = V_inf + c Omega^-p through Omega = 8, 10, 12 (rule PT2's basis_term, unchanged, on
        the points V(8, 8) + q10, V(10, 10), V(12, 10) with q10 = V(10, 10) - V(10, 8), whose steps are D10 and
        D12; if no p > 0 fits, that is if rho >= ln(12/10)/ln(10/8) = 0.8171, the variant has no value). Taking
        D10 at order 8 is allowed by the measured order steps: |V(Omega, 10) - V(Omega, 8)| is at most 8.1e-10 at
        Omega = 10 (PT3) and 2.7e-9 at Omega = 6 (PT1) for every row and variant, at most 1.4e-3 of |D10|;
      the quadrature term: the larger of PT1's quadrature term (twice |V(6, 10) - V(6, 8)|, from pt1_value.json)
        and twice |q10| (PT3's row and PT1's (10, 8) row), for the same row and variant: order 8's error,
        measured at Omega = 6 and 10, carried as the bound for order 10's at Omega = 12 (not measured there);
      the noise term: |row from the perturbed vectors - row| at (12, 10);
      half the |asymmetry| at (12, 10).
  - Checks; if any of (1) to (6) fails, the rule gives no value for either row; if (7) or (8) fails for a variant,
    that variant has no value; if (9) fails, the row has no value:
    (1) to (5): PT1's checks (1) to (5) (pt1_spin_rows_p.global_checks, unchanged) on the production row: the
        norm to 1e-6; check A to 1e-12; check B to 1e-10; check C to 1e-4 (PT1's limit for order 10); check D
        (s_g to 1e-4, the transformed sum equal to the plain sum to 1e-3 of the forms' scale);
    (6) in place of PT1's check E, which needs a PS1 row at the same basis and order:
        (a) pt1_value.json is rule PT1's, its six checks pass and both its rows have a value;
        (b) PT1's committed rows (8, 8) and (10, 8), read through PT1's loader, give exactly the transformed and
            plain rows that PT1's value file records, for both variants and both rows;
        (c) pt3_reading.json is rule PT3's and all its checks pass; PT3's committed row (10, 10), read through
            PT3's loader, gives exactly the order-10 rows its reading records, and PT1's (10, 8) row its order-8
            rows (for every row and variant it records);
        (d) the production row has PT1's chunk, noise size and check B setting, the state 2^3P, Omega = 12, order
            10 and more basis functions than PT3's row; it records a merge of 4 parts; the committed parts are
            exactly parts 0 to 3 of 4 of this rule, each with one thread, Omega = 12, order 10, chunk 1500 and the
            row's N and energy string; their chunks cover the rule's 2,840 chunks (4,259,960 points) once each;
            and the row's record of the parts' times, hosts, threads and peak memory is the committed parts';
        (e) the plain sum continues PT1's plain sequence: for both rows, D12_plain = plain(12, 10) - plain(10, 10)
            has the sign of D10_plain = plain(10, 8) - plain(8, 8), and |D12_plain| < |D10_plain|. Like PT2's
            (6d), this is weaker than check E: the plain sum is not tested against an independent code path at
            Omega = 12; PT1's check E did so at Omega = 6, 8 and 10 with this code.
    (7) for each variant, at (12, 10): the transformed forms satisfy Cauchy-Schwarz, (Q' x Q)^2 <= (Q x Q)(Q' x Q'),
        and Q x Q, Q' x Q' < 0; and rho < 1 (the steps shrink);
    (8) for each variant: |D12| is smaller than |D12_plain| (the transformation helps), and the noise term and half
        the asymmetry are each at most 1 % of |value|;
    (9) for 3P^o, if both variants have a value: they agree within the sum of their u.
    A rule that gives no value is not changed afterwards.
  - As information (no part of any value, u or check): D10, D12, rho and the power exponent beside PT1's; the
    change of value and u from PT1's; check D's two numbers and check C at (12, 10) beside PT3's (10, 10) and
    PT2's (12, 8), and their ratios (12, 10) / (12, 8) (NOTES 77d's extrapolation: about 0.1); PT2's rows at
    (12, 8) and V(12, 10) - V(12, 8).
  - Use: PT4 changes no total or table itself. If it gives a value for a row, a later rule, pushed before its
    values, may put PT4's value and u in place of PT1's for that row in the 2^3P assembly (S_spin: the 3P^o (Q_B)
    and 1P^o (Q_C) rows, each counted once, as rule S11 put PT1's there), and the per-term table may then list
    PT4's rows. If PT4 gives no value for a row, PT1's stays the one in use.
  - Forecast, written now and not part of the rule: each part in 25 to 40 minutes (the fast test set runs beside
    the parts for their first minutes) and under 2.5 GB; the merge in 6 to 12 minutes and under 3 GB; check D
    passes, with its transformed-equals-plain gap between 2e-5 and 5e-4 for both forms and its s_g part below
    1e-6; checks (1) to (8) pass; the rows close to PT2's at (12, 8), since the order moved every row by at most
    2.7e-9 at Omega = 6 and 10: 'full' 3P^o within 1e-8 of -0.015992648, so D12 near -3.12e-5, rho near 0.48, p
    near 2.6, and u near 6.3e-5 (2 |D12| 6.2e-5, plus a noise term near 6e-7), 'full' again the variant with the
    smaller u; 'nuclear' 3P^o near -0.0155389 with u near 5.5e-4, so check (9) passes (a gap near 4.5e-4 against
    about 6.2e-4); 1P^o within 1e-9 of -0.057030349, u near 3.3e-7, most of it the noise term (larger than PT1's
    1.75e-7).

Not blind. Known when this rule was written: PT1's rows, value, u and output; PT2's row, checks and output at
(12, 8), including its rows (information only, NOTES 76g), from which PT4's rows are largely foreseen (above);
PT3's row, readings and output at (10, 10); PS1's plain rows; the printed rows (3P^o -0.008025, 1P^o -0.028515),
M3's reading, and that PT1's rows agree with twice the printed values in the per-term table (table_w5.py); this
run's timing probe (no sums kept). No part or row of PT1's code at (12, 10) had been formed before this rule was
pushed. What PT4 tests is check D at Omega = 12 and order 10, and with it whether rows at Omega = 12 can be used.
"""

import argparse
import json
import math
import os
import pathlib
import resource
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ps3_fo_rows_p as ps3  # noqa: E402  (rule PS3: the host record, unchanged)
import pt1_spin_rows_p as pt1  # noqa: E402  (rule PT1: its settings, loader and checks (1) to (5), unchanged)
import pt2_spin_rows_omega12_p as pt2  # noqa: E402  (rule PT2: its basis term, unchanged; its row as information)
import pt3_quadrature_omega10_p as pt3  # noqa: E402  (rule PT3: its loader and its row (10, 10))
import pt_split_p as split  # noqa: E402  (the split tool of run 68, unchanged)

VALUE_ROW = (12, 10)
PRODUCTION = (VALUE_ROW,)
K_PARTS = 4
N_POINTS = 4259960  # ea_prime.log_rule(10)'s points (NOTES 77c); tested against the rule itself
N_CHUNKS = -(-N_POINTS // pt1.CHUNK)  # 2,840
PT1_PREV = ((8, 8), (10, 8))  # PT1's committed rows: D10 at order 8
PT3_ROW = (10, 10)  # PT3's committed row: the Omega = 10 row of order 10
PT2_ROW = (12, 8)  # PT2's row: information only
LABELS = pt1.LABELS  # ("3Po", "1Po")
VARIANTS = ("nuclear", "full")
P_LIMIT = pt2.P_LIMIT  # ln(12/10)/ln(10/8)
ROWS_DIR = HERE / "pt4_rows"
PARTS_DIR = ROWS_DIR / "parts"
VALUE_FILE = HERE / "pt4_value.json"
OUTPUT_FILE = HERE / "pt4_value_output.txt"
PT1_CHECKS = ("(1) norm", "(2) check A", "(3) check B", "(4) check C", "(5) check D", "(6) check E")


def row_file(key=VALUE_ROW, directory=ROWS_DIR):
    return pathlib.Path(directory) / f"pt4_O{key[0]}_n{key[1]}.json"


def part_file(index, directory=PARTS_DIR):
    return pathlib.Path(directory) / f"pt4_O{VALUE_ROW[0]}_n{VALUE_ROW[1]}_part{index}of{K_PARTS}.json"


def run_part(index, directory=PARTS_DIR, log=print):
    """Part `index` of rule PT4's row: pt_split_p.run_part, unchanged, with one thread."""
    if not (isinstance(index, int) and 0 <= index < K_PARTS):
        raise SystemExit(f"part {index} is not a part 0 to {K_PARTS - 1} of rule PT4")
    if os.environ.get("OMP_NUM_THREADS") != "1":
        raise SystemExit("rule PT4's parts run with OMP_NUM_THREADS=1")
    f = part_file(index, directory)
    if f.exists():
        raise SystemExit(f"{f} exists: rule PT4's parts are never rerun")
    f.parent.mkdir(parents=True, exist_ok=True)
    data = split.run_part(VALUE_ROW[0], VALUE_ROW[1], K_PARTS, index, log=log)
    data["rule"] = "PT4"
    f.write_text(json.dumps(data, indent=1, default=float) + "\n")
    return f


def load_parts(directory=PARTS_DIR):
    parts = []
    for k in range(K_PARTS):
        f = part_file(k, directory)
        if not f.exists():
            raise SystemExit(f"missing part {f.name}: rule PT4's row cannot be formed")
        d = json.loads(f.read_text())
        if d.get("rule") != "PT4" or d.get("index") != k or d.get("parts") != K_PARTS:
            raise SystemExit(f"{f.name} is not part {k} of {K_PARTS} of rule PT4")
        parts.append(d)
    return parts


def run_merge(rows_dir=ROWS_DIR, parts_dir=PARTS_DIR, log=print):
    """The production row from the four parts: pt_split_p.merged_row, unchanged, with two threads."""
    if os.environ.get("OMP_NUM_THREADS") != "2":
        raise SystemExit("rule PT4's merge runs with OMP_NUM_THREADS=2")
    f = row_file(VALUE_ROW, rows_dir)
    if f.exists():
        raise SystemExit(f"{f} exists: rule PT4's row is never re-formed")
    parts = load_parts(parts_dir)
    host = ps3.host_record()
    data = split.merged_row(parts, log=log)  # PT1's row code on the merged sums
    data["rule"] = "PT4"
    data["host"] = host
    data["threads"] = os.environ.get("OMP_NUM_THREADS")
    data["peak_rss_kB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    f.write_text(json.dumps(data, indent=1, default=float) + "\n")
    return f


def load_rows(directory=ROWS_DIR):
    f = row_file(VALUE_ROW, directory)
    if not f.exists():
        raise SystemExit(f"missing production row {f.name}: rule PT4 gives no value")
    d = json.loads(f.read_text())
    if (d["omega"], d["quadrature_n"]) != VALUE_ROW or d.get("rule") != "PT4":
        raise SystemExit(f"{f.name} is not the production row {VALUE_ROW} of rule PT4")
    return {VALUE_ROW: d}


def load_inputs():
    """PT1's value file and committed rows, PT3's reading file and committed row, PT2's row (information only)."""
    pt1_value = json.loads(pt1.VALUE_FILE.read_text())
    pt1_rows = pt1.load_rows()
    pt3_reading = json.loads(pt3.VALUE_FILE.read_text())
    pt3_rows = pt3.load_rows()
    pt2_rows = pt2.load_rows()
    return pt1_value, pt1_rows, pt3_reading, pt3_rows, pt2_rows


def split_check(new, parts):
    """Check (6d)'s part on the parts: (passed, detail)."""
    sp = new.get("split") or {}
    ok = sp.get("parts") == K_PARTS and len(parts) == K_PARTS
    ok = ok and sorted(p.get("index") for p in parts) == list(range(K_PARTS))
    for p in parts:
        ok = ok and (p.get("rule") == "PT4" and p.get("tool") == "pt_split_p" and p.get("parts") == K_PARTS
                     and p.get("threads") == "1" and p.get("omega") == VALUE_ROW[0]
                     and p.get("quadrature_n") == VALUE_ROW[1] and p.get("chunk") == pt1.CHUNK
                     and p.get("N") == new["N"] and p.get("E") == new["E"])
    chunks = sorted(c for p in parts for c in p.get("chunks", []))
    points = sum(p.get("points", 0) for p in parts)
    ok = ok and chunks == list(range(N_CHUNKS)) and points == N_POINTS
    by_index = sorted(parts, key=lambda p: p.get("index"))
    ok = ok and (sp.get("part_seconds") == [p.get("seconds") for p in by_index]
                 and sp.get("part_hosts") == [p.get("host") for p in by_index]
                 and sp.get("part_threads") == [p.get("threads") for p in by_index]
                 and sp.get("part_peak_rss_kB") == [p.get("peak_rss_kB") for p in by_index])
    detail = (f"{len(parts)} parts, threads {[p.get('threads') for p in by_index]}, {len(chunks)} chunks, {points} "
              f"points; the row's record of the parts is theirs: {sp.get('part_seconds')} s")
    return bool(ok), detail


def input_checks(new, parts, pt1_value, pt1_rows, pt3_reading, pt3_rows):
    """Check (6), in place of PT1's check E: name -> (passed, detail)."""
    out = {}
    c = pt1_value.get("checks", {})
    ok_a = (pt1_value.get("rule") == "PT1" and sorted(c) == sorted(PT1_CHECKS) and all(c[k][0] is True for k in c)
            and all(pt1_value["rows"][lab]["value"] is not None for lab in LABELS))
    out["(6a) PT1's file"] = (bool(ok_a), "rule PT1, its six checks pass, both rows have a value")
    ok_b = True
    for lab in LABELS:
        for var in VARIANTS:
            rec = pt1_value["rows"][lab]["variants"][var]
            for k in PT1_PREV:
                kk = f"{k[0]},{k[1]}"
                r = pt1_rows[k]["rows"][var][lab]
                ok_b = ok_b and rec["rows"][kk] == r["row"] and rec["rows_plain"][kk] == r["row_plain"]
    out["(6b) PT1's committed rows"] = (bool(ok_b), "rows (8, 8) and (10, 8) are those of PT1's value file")
    c3 = pt3_reading.get("checks", {})
    ok_c = pt3_reading.get("rule") == "PT3" and len(c3) > 0 and all(v[0] is True for v in c3.values())
    n_rec = 0
    for lab, recs in pt3_reading.get("reading_2", {}).items():
        for var, y in recs.items():
            n_rec += 1
            ok_c = ok_c and (y["row_order10"] == pt3_rows[PT3_ROW]["rows"][var][lab]["row"]
                             and y["row_order8"] == pt1_rows[(10, 8)]["rows"][var][lab]["row"])
    ok_c = ok_c and n_rec == 3
    out["(6c) PT3's file and row"] = (bool(ok_c), f"rule PT3, its checks pass, its row (10, 10) and PT1's (10, 8) "
                                                  f"give the {n_rec} rows its reading records")
    q = pt3_rows[PT3_ROW]
    ok_d = (new["chunk"] == pt1.CHUNK and new["noise_eps"] == pt1.NOISE_EPS and new["check_b"] is True
            and new["state"] == "2^3P" and new["omega"] == VALUE_ROW[0] and new["quadrature_n"] == VALUE_ROW[1]
            and new["N"] > q["N"])
    ok_s, det_s = split_check(new, parts)
    out["(6d) settings and parts"] = (bool(ok_d and ok_s), f"chunk {new['chunk']}, noise {new['noise_eps']}, check B "
                                                           f"{new['check_b']}, N {new['N']} (PT3's (10, 10): "
                                                           f"{q['N']}); {det_s}")
    ok_e, det = True, []
    for lab in LABELS:
        p8 = pt1_rows[(8, 8)]["rows"]["full"][lab]["row_plain"]
        p10 = pt1_rows[(10, 8)]["rows"]["full"][lab]["row_plain"]
        p10_10 = q["rows"]["full"][lab]["row_plain"]
        p12 = new["rows"]["full"][lab]["row_plain"]
        d10p, d12p = p10 - p8, p12 - p10_10
        ok_e = ok_e and d10p * d12p > 0 and abs(d12p) < abs(d10p)
        det.append(f"{lab}: D10_plain {d10p:+.3e}, D12_plain {d12p:+.3e}")
    out["(6e) the plain sum continues"] = (bool(ok_e), "; ".join(det))
    return out


def variant_value(new, pt1_rows, pt1_value, pt3_rows, variant, lab, pt2_rows=None):
    """Value, u, checks (7) and (8) and the information for one row and variant."""
    r8 = pt1_rows[(8, 8)]["rows"][variant][lab]
    r10_8 = pt1_rows[(10, 8)]["rows"][variant][lab]
    r10 = pt3_rows[PT3_ROW]["rows"][variant][lab]
    x = new["rows"][variant][lab]
    v8, v10_8, v10, v12 = r8["row"], r10_8["row"], r10["row"], x["row"]
    q10 = v10 - v10_8
    basis, rho, d10, d12, power, p = pt2.basis_term(v8 + q10, v10, v12)
    d10p = r10_8["row_plain"] - r8["row_plain"]
    d12p = x["row_plain"] - r10["row_plain"]
    quad_pt1 = pt1_value["rows"][lab]["variants"][variant]["u_parts"]["quadrature"]
    quad = max(quad_pt1, 2 * abs(q10))
    noise = abs(x["row_noise"] - x["row"])
    asym = 0.5 * abs(x["asymmetry"])
    value = v12
    cs = x["QpQ"] ** 2 <= x["QQ"] * x["QpQp"] and x["QQ"] < 0 and x["QpQp"] < 0
    c7 = bool(cs and rho < 1)
    c8 = bool(abs(d12) < abs(d12p) and noise <= 0.01 * abs(value) and asym <= 0.01 * abs(value))
    ok = c7 and c8 and basis is not None
    u = (basis + quad + noise + asym) if basis is not None else None
    old = pt1_value["rows"][lab]["variants"][variant]
    info = {"pt1": {"candidate_value": old["candidate_value"], "candidate_u": old["candidate_u"], "rho": old["rho"],
                    "p": old["p"], "power_tail": old["power_tail"]}, "q10": q10}
    if pt2_rows is not None:
        y = pt2_rows[PT2_ROW]["rows"][variant][lab]
        info["pt2_row_12_8"] = y["row"]
        info["pt2_plain_12_8"] = y["row_plain"]
        info["order_step_12"] = v12 - y["row"]
        info["pt2_noise_12_8"] = abs(y["row_noise"] - y["row"])
    return {"value": value if ok else None, "u": u if ok else None, "candidate_value": value, "candidate_u": u,
            "u_parts": {"basis": basis, "quadrature": quad, "noise": noise, "half_asymmetry": asym},
            "quadrature_pt1": quad_pt1, "twice_q10": 2 * abs(q10),
            "twice_step": 2 * abs(d12), "geometric_tail": abs(d12) * rho / (1 - rho) if rho < 1 else None,
            "power_tail": power, "p": p, "rho": rho, "D10": d10, "D12": d12, "D10_plain": d10p, "D12_plain": d12p,
            "check7": c7, "check8": c8,
            "rows": {"8,8": v8, "10,8": v10_8, "10,10": v10, "12,10": v12},
            "rows_plain": {"8,8": r8["row_plain"], "10,8": r10_8["row_plain"], "10,10": r10["row_plain"],
                           "12,10": x["row_plain"]},
            "information": info}


def check_d_information(new, pt3_rows, pt2_rows):
    """Check D's two numbers and check C at (12, 10), PT3's (10, 10) and PT2's (12, 8) (information only)."""
    out = {}
    for lab in LABELS:
        rec = {}
        for name, d in (("12,10", new), ("10,10", pt3_rows[PT3_ROW]), ("12,8", pt2_rows[PT2_ROW])):
            f = d["forms"]["full"][lab]
            rec[name] = {"checkD_T_rel": f["checkD_T_rel"], "checkD_sg_dev": f["checkD_sg_dev"],
                         "checkC_rel": f["checkC_rel"]}
        rec["ratio_T_12"] = rec["12,10"]["checkD_T_rel"] / rec["12,8"]["checkD_T_rel"]
        rec["ratio_sg_12"] = rec["12,10"]["checkD_sg_dev"] / rec["12,8"]["checkD_sg_dev"]
        out[lab] = rec
    return out


def apply_rule(rows, parts, pt1_value, pt1_rows, pt3_reading, pt3_rows, pt2_rows):
    """Rule PT4 on its row and parts and on PT1's and PT3's committed files. Returns (result, text)."""
    new = rows[VALUE_ROW]
    checks = pt1.global_checks({VALUE_ROW: new})
    checks.pop("(6) check E")  # needs a PS1 row at the same basis and order; replaced by (6a) to (6e)
    checks.update(input_checks(new, parts, pt1_value, pt1_rows, pt3_reading, pt3_rows))
    ok_all = all(p for p, _ in checks.values())
    values = {}
    for lab in LABELS:
        var = {name: variant_value(new, pt1_rows, pt1_value, pt3_rows, name, lab, pt2_rows) for name in VARIANTS}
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
    info_d = check_d_information(new, pt3_rows, pt2_rows)
    sp = new.get("split", {})
    lines = ["Rule PT4 (W5 run 69): the 3P^o (Q_B) and 1P^o (Q_C) spin rows of 2^3P by PT1's transformed sum at "
             "Omega = 12, quadrature order 10, in four parts (estimates)", ""]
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
            o = y["information"]["pt1"]
            opt = "none" if o["power_tail"] is None else f"{o['power_tail']:.2e} (p = {o['p']:.2f})"
            lines.append(f"  D10 = {y['D10']:.3e} (order 8), D12 = {y['D12']:.3e} (order 10; plain "
                         f"{y['D12_plain']:.3e}), rho = {y['rho']:.3f}, power tail {pt_}; checks (7) "
                         f"{'pass' if y['check7'] else 'FAIL'}, (8) {'pass' if y['check8'] else 'FAIL'}")
            lines.append(f"  (PT1, through Omega = 6, 8, 10: rho = {o['rho']:.3f}, power tail {opt}; candidate "
                         f"{o['candidate_value']:.12f}, u {o['candidate_u']:.2e})")
            parts_u = ", ".join(f"{k} {'none' if v is None else f'{v:.2e}'}" for k, v in y["u_parts"].items())
            cu = "none" if y["candidate_u"] is None else f"{y['candidate_u']:.2e}"
            lines.append(f"  candidate {y['candidate_value']:.12f}, u {cu} ({parts_u}; 2|D12| {y['twice_step']:.2e}; "
                         f"quadrature: PT1's {y['quadrature_pt1']:.2e}, 2|q10| {y['twice_q10']:.2e})")
            inf = y["information"]
            if "pt2_row_12_8" in inf:
                lines.append(f"  information: PT2's (12,8) {inf['pt2_row_12_8']:.12f} (noise {inf['pt2_noise_12_8']:.2e});"
                             f" V(12,10) - V(12,8) = {inf['order_step_12']:+.3e}; q10 = {inf['q10']:+.3e}")
        verdict = "no value" if x["value"] is None else f"value {x['value']:.12f}, u {x['u']:.2e}"
        lines.append(f"  => {lab}: variant '{x['variant']}', check (9) {'pass' if x['check9'] else 'FAIL'}: {verdict}"
                     f"; PT1's: {x['pt1_value']['value']:.12f}, u {x['pt1_value']['u']:.2e}")
        lines.append("")
    lines.append("As information: check D (transformed = plain gap; s_g part) and check C, at (12,10), PT3's (10,10) and "
                 "PT2's (12,8)")
    for lab, d in info_d.items():
        lines.append(f"    {lab}: (12,10) {d['12,10']['checkD_T_rel']:.2e}; {d['12,10']['checkD_sg_dev']:.2e}; C "
                     f"{d['12,10']['checkC_rel']:.2e} | (10,10) {d['10,10']['checkD_T_rel']:.2e}; "
                     f"{d['10,10']['checkD_sg_dev']:.2e}; C {d['10,10']['checkC_rel']:.2e} | (12,8) "
                     f"{d['12,8']['checkD_T_rel']:.2e}; {d['12,8']['checkD_sg_dev']:.2e}; C {d['12,8']['checkC_rel']:.2e}"
                     f" | ratios (12,10)/(12,8): {d['ratio_T_12']:.3g}; {d['ratio_sg_12']:.3g}")
    lines.append("")
    lines.append("Every number here is an estimate; no printed value is used or compared here.")
    return {"rule": "PT4", "checks": {k: [bool(p), d] for k, (p, d) in checks.items()}, "rows": values,
            "information_check_D": info_d, "row_N": new["N"], "merge_seconds": new["seconds"],
            "part_seconds": sp.get("part_seconds")}, "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("part")
    p.add_argument("--index", type=int, required=True)
    sub.add_parser("merge")
    sub.add_parser("value")
    args = ap.parse_args(argv)
    if args.cmd == "part":
        print(run_part(args.index))
        return
    if args.cmd == "merge":
        print(run_merge())
        return
    if VALUE_FILE.exists():
        raise SystemExit(f"{VALUE_FILE} exists: rule PT4 is applied once")
    rows = load_rows()
    parts = load_parts()
    data, text = apply_rule(rows, parts, *load_inputs())
    VALUE_FILE.write_text(json.dumps(data, indent=1) + "\n")
    OUTPUT_FILE.write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
