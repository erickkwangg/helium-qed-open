#!/usr/bin/env python3
"""Task W5, run 91: rule PQ3, a test of rule PQ2's basis term (the power-law tail of the 3F^o (Q_D) spin row of
helium 2^3P, fitted through Omega_F = 4, 5, 6) by two larger rows, and a value from the larger rows (estimates).

    OMP_NUM_THREADS=1 python helium/w5/pq3_fo_tail_p.py part --omega-f 7 --index K    # K = 0, 1
    OMP_NUM_THREADS=1 python helium/w5/pq3_fo_tail_p.py part --omega-f 8 --index K    # K = 0, 1, 2, 3
    python helium/w5/pq3_fo_tail_p.py merge --omega-f 7
    python helium/w5/pq3_fo_tail_p.py merge --omega-f 8
    python helium/w5/pq3_fo_tail_p.py value                                          # rule PQ3 on pq3_rows/

Why (NOTES 91e, 92h item 3, 99g item 4). Rule PQ2 (pq2_fo_row_p.py, run 82) gives the 3F^o (Q_D) row by PT1's
transformed sum with u = T3(u_D): V(10, 6, 8) = -0.000491933696, u 3.93e-6, in S_spin(2^3P) (counted twice) since
rule S21. Its u is almost all its basis term, the power tail of V = V_inf + c Omega_F^-p through the rows at
Omega_F = 4, 5, 6 (p = 1.41, tail 3.91e-6). Three rows fix such a law exactly, so nothing in PQ2 tests it. Rows at
Omega_F = 7 and 8 do: a row at (10, 8, 8) takes about 43 minutes on one thread (run 81's probe), so this rule splits
the quadrature into parts (fo_split_p.py, as rule PT10 split PT1's row).

What is computed: fo_transformed_qd_p.py (run 81; its docstring has the identity, the normalization and checks A to
F), through fo_split_p.py (this run; merged rows equal unsplit ones to the sums' rounding, tested). The row is
PQ2's: (1/(3 pi)) T_3Fo, the Q_D x Q_D sum restricted to the 3F^o family, normalized as sum_i <Psi^i|Psi^i> = 1,
entering E_SE^sec twice; the same state, family, basis, quadrature and conventions.

RULE PQ3 (written and pushed before any of its parts; PREREGISTRATION.md section 2; PQ2's form):
  - Production rows, fixed now; nothing else counts: fo_transformed_qd_p.row with PQ2's settings (quadrature
    ea_prime.log_rule, double precision, prec 512, chunk 1500, noise size 1e-13 with seed 20261232, check D's y
    PT1's, check B on) at (Omega of the state, Omega_F, order) = (10, 7, 8) in 2 parts and (10, 8, 8) in 4 parts,
    split and merged by fo_split_p.py (part k of K: the chunks c with c mod K = k); each part in a process of its
    own, one thread; each row merged once, in a process of its own. Parts and merged rows are committed as
    produced, with host, threads, peak memory and time. The parts may run at the same time as each other.
  - Known rows, taken as they are: PQ2's six committed production rows (pq2_rows/) and its value file
    (pq2_value.json), pinned by SHA-256 (KNOWN_SHA256); the rule gives no value and no verdict if any differs.
  - Notation: V_F, the transformed row at (10, F, 8), F = 4, 5, 6 PQ2's rows and F = 7, 8 this rule's;
    D_F = V_F - V_{F-1}. The power law through F-2, F-1, F: PQ2's formula (pq2_fo_row_p.basis_term) moved up,
    rho_F = |D_F / D_{F-1}|, p from ((F)^-p - (F-1)^-p)/((F-1)^-p - (F-2)^-p) = rho_F, c = D_F/(F^-p - (F-1)^-p),
    limit L_F = V_F - c F^-p; no law (none formed) unless D_{F-1} and D_F have the same sign and
    rho_F < ln(F/(F-1))/ln((F-1)/(F-2)) (through 6, 7, 8: 0.8662).
  - THE TEST of PQ2's tail, a verdict 'holds', 'fails' or 'not formed':
      'not formed' if check (0) fails or any of checks (1) to (6) fails for either new row;
      else 'holds' if both
        (T1) D7 and D8 have D6's sign and |D8| < |D7| < |D6| (the steps keep falling), and
        (T2) the power law through F = 6, 7, 8 is formed and its limit lies inside PQ2's interval,
             |L_8 - V6| <= u_PQ2 (3.93e-6, PQ2's committed u);
      else 'fails'.
    As readings, not part of the verdict: p through 6, 7, 8 against PQ2's p = 1.41 (through 4, 5, 6) and the law
    through 5, 6, 7; D7 and D8 against PQ2's law continued (its forecast of them).
  - VALUE: the transformed row V8 = V(10, 8, 8).
  - u, added linearly:
      the basis term, the largest of: twice |D8|; the geometric tail |D8| rho_8/(1 - rho_8); and, when D7 and D8
        have the same sign, the power tail |c| 8^-p of the law through 6, 7, 8 (if D7 and D8 have the same sign
        and no p > 0 fits, that is if rho_8 >= 0.8662, the rule gives no value);
      the state term: PQ2's, 4 |V(10, 6, 8) - V(8, 6, 8)| = 1.8e-8, measured at Omega_F = 6, not 8. A row at
        (8, 8, 8) would cost as much as (10, 8, 8), and the state term is under 0.5 % of PQ2's u (a judgment);
      the quadrature term: PQ2's, twice |V(6, 2, 10) - V(6, 2, 8)| (NOTES 91e: measured at (6, 2));
      the noise term: |row from the perturbed vector - row| at (10, 8, 8).
  - Checks; if any of (0) to (9) fails, the rule gives no value:
    (0) the known files' SHA-256, and PQ2's value is its row V(10, 6, 8); each new row is this rule's merge of
        all its parts (fo_split_p's own checks: the parts cover the rule's chunks once each, the same state and
        basis, the same y);
    (1) the quadrature gives the state's norm, |norm_ratio - 1| <= 1e-6, in both new rows;
    (2) check A: the splits of X and u_D hold to 1e-12 (relative), both new rows;
    (3) check B: the two projections of the source agree, max |difference| <= 1e-10 x their scale, both;
    (4) check C: s_g by the Laplacian and the kinetic routes agree to 1e-3 x the scale of s_g (order 8), both;
    (5) check D: with u = sum y_m B_m, s_g equals (H - E S) y to 1e-4 relative and the transformed sum equals the
        plain sum to 1e-3 relative (of |T_y| + |its correction|), both;
    (6) check E: the new rows' plain parts equal PS3's committed plain rows at (10, 7, 8) and (10, 8, 8)
        (ps3_rows/) to 1e-12;
    (7) T < 0 and T_plain < 0 in both new rows; rho_8 < 1;
    (8) |D8| is smaller than the plain rows' |D8| (from the new rows' plain parts), and the noise term is at most
        1 % of |value|;
    (9) value - u <= -0.000456968967, PS6's committed plain row at (10, 11, 8) (PQ2's check (9)).
    A rule that gives no value is not changed afterwards; a new rule would say which rows it knew.
  - Reading RA, not a check: PQ3's value against PQ2's: 'consistent' if they differ by at most the sum of their u,
    else 'inconsistent'.
  - Use: if PQ3 gives a value, a later rule, pushed before its values, may put PQ3's value and u in place of PQ2's
    3F^o (Q_D) row in the 2^3P assembly (S_spin, still counted twice) if PQ3's u is below PQ2's (3.93e-6) or the
    test reads 'fails' (then PQ2's u is in question and PQ3's rests on larger rows), whatever RA reads; it must
    report RA and the test's verdict. Otherwise PQ2's row stays in use.
  - Forecast (from PQ2's rows and run 81's probe; not a check). If PQ2's law held exactly, D7 = -7.6e-7 and
    D8 = -5.4e-7, V8 = -0.00049324, the tail through 6, 7, 8 2.6e-6 and u about 2.6e-6. I expect: checks (0) to
    (9) pass; check D's transformed = plain at (10, 8, 8) between 1e-5 and 1e-3; T1 holds; p through 6, 7, 8
    between 0.8 and 2.0; the test 'holds' (I give it about 70 %: PQ2's law would have to be off by more than its
    whole tail for T2 to fail, but the plain rows' local power rose with Omega_F, NOTES 91d); V8 between
    -0.000496 and -0.000492; u between 1.5e-6 and 4.5e-6, more likely than not below PQ2's 3.93e-6; RA
    'consistent'; the parts at F = 7 about 10 to 14 minutes each, at F = 8 about 8 to 12; the merges about 6 to 10
    minutes (F = 7) and 10 to 18 minutes (F = 8), each under 2 GB.

Not blind. Known when this rule was written: PQ2's rows, value, u, p and RA; PS3's plain rows at (10, 7, 8) and
(10, 8, 8) (-0.000439144895, -0.000444908521; check E's references) and PS4's to PS6's at Omega_F = 9 to 11; run 81's
tool, trials and timing probe; S21's use of PQ2's row. No transformed 3F^o row at Omega_F above 6 existed. Not
opened in this run: the printed 3F^o (Q_D) row of Table 3 and every earlier comparison with it.
"""

import argparse
import hashlib
import json
import math
import os
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fo_split_p as fs  # noqa: E402
import pq2_fo_row_p as pq2  # noqa: E402  (its known rows and checks)

ROWS_DIR = HERE / "pq3_rows"
PARTS_DIR = ROWS_DIR / "parts"
VALUE_FILE = HERE / "pq3_value.json"
OUTPUT_FILE = HERE / "pq3_value_output.txt"
OMEGA, ORDER = 10, 8
NEW = {7: 2, 8: 4}                       # Omega_F -> number of parts
NEW_ROWS = tuple((OMEGA, f, ORDER) for f in NEW)
VALUE_ROW = (10, 8, 8)
CHUNK, PREC, NOISE_EPS = pq2.CHUNK, pq2.PREC, pq2.NOISE_EPS
PLAIN_BOUND = pq2.PLAIN_BOUND           # PS6's committed plain row at (10, 11, 8)
P_LIMIT_8 = math.log(8 / 7) / math.log(7 / 6)
KNOWN_SHA256 = {
    "pq2_rows/pq2_O10_F4_n8.json": "782879bebe753679c53af195023f6b6374082e2826d85466ccef0ad00c990782",
    "pq2_rows/pq2_O10_F5_n8.json": "b2bf571c15289c1af201208480a096e0545a09cc1479224097116103053a16a4",
    "pq2_rows/pq2_O10_F6_n8.json": "fbf2fa320f22ba68219d9f3ed86a9cb6357d4c2922cd64802f23e6c9fe212e13",
    "pq2_rows/pq2_O6_F2_n10.json": "12bede4f5a0e1d2f8b55c8879e452bf825263980920e5eb6cc8c35ebd6820e76",
    "pq2_rows/pq2_O6_F2_n8.json": "20b5b7c913963b6afb03738aead1eb8ffc37c7afdbe94d832f9de64ea4913ac8",
    "pq2_rows/pq2_O8_F6_n8.json": "aae9b1b9751f507a00582bbfc375cff9879d9b80f2e3f8c0a35de6df1367397c",
    "pq2_value.json": "812f03d5ef442dc7318917a332b2c5d32dbbe0b16bbd933887580c086e407093",
}


def part_file(omega_f, index, directory=PARTS_DIR):
    return pathlib.Path(directory) / f"pq3_O{OMEGA}_F{omega_f}_n{ORDER}_part{index}of{NEW[omega_f]}.json"


def row_file(omega_f, directory=ROWS_DIR):
    return pathlib.Path(directory) / f"pq3_O{OMEGA}_F{omega_f}_n{ORDER}.json"


def run_part(omega_f, index, directory=PARTS_DIR):
    if omega_f not in NEW or not (isinstance(index, int) and 0 <= index < NEW[omega_f]):
        raise SystemExit(f"part {index} of Omega_F = {omega_f} is not a part of rule PQ3")
    if os.environ.get("OMP_NUM_THREADS") != "1":
        raise SystemExit("rule PQ3's parts run with OMP_NUM_THREADS=1")
    f = part_file(omega_f, index, directory)
    if f.exists():
        raise SystemExit(f"{f} exists: rule PQ3's parts are never rerun")
    f.parent.mkdir(parents=True, exist_ok=True)
    data = fs.run_part(OMEGA, omega_f, ORDER, NEW[omega_f], index, prec=PREC)
    data["rule"] = "PQ3"
    f.write_text(json.dumps(data, indent=1, default=float) + "\n")
    return f


def load_parts(omega_f, directory=PARTS_DIR):
    parts = []
    for k in range(NEW[omega_f]):
        f = part_file(omega_f, k, directory)
        if not f.exists():
            raise SystemExit(f"missing part {f.name}: rule PQ3's row at Omega_F = {omega_f} cannot be formed")
        d = json.loads(f.read_text())
        if d.get("rule") != "PQ3" or d.get("tool") != "fo_split_p" or d.get("index") != k \
                or d.get("parts") != NEW[omega_f] or (d["omega"], d["omega_f"], d["quadrature_n"]) \
                != (OMEGA, omega_f, ORDER) or d.get("chunk") != CHUNK or d.get("threads") != "1":
            raise SystemExit(f"{f.name} is not part {k} of rule PQ3's row at Omega_F = {omega_f}")
        parts.append(d)
    return parts


def run_merge(omega_f, parts_dir=PARTS_DIR, rows_dir=ROWS_DIR):
    if omega_f not in NEW:
        raise SystemExit(f"Omega_F = {omega_f} is not a row of rule PQ3")
    out = row_file(omega_f, rows_dir)
    if out.exists():
        raise SystemExit(f"{out} exists: rule PQ3's rows are merged once")
    data = fs.merged_row(load_parts(omega_f, parts_dir), prec=PREC, noise_eps=NOISE_EPS)
    data["quadrature_rule"] = data.pop("rule")           # 'log': ea_prime.log_rule
    data["rule"] = "PQ3"
    out.write_text(json.dumps(data, indent=1, default=float) + "\n")
    return out


def known_files_ok(base=HERE):
    """Check (0)'s first half: name -> True if the file's SHA-256 is the pinned one."""
    return {name: (pathlib.Path(base) / name).exists()
            and hashlib.sha256((pathlib.Path(base) / name).read_bytes()).hexdigest() == h
            for name, h in KNOWN_SHA256.items()}


def load_new_rows(directory=ROWS_DIR):
    rows = {}
    for f_ in NEW:
        f = row_file(f_, directory)
        if not f.exists():
            raise SystemExit(f"missing row {f.name}: rule PQ3 gives no value and no verdict")
        d = json.loads(f.read_text())
        if (d["omega"], d["omega_f"], d["quadrature_n"]) != (OMEGA, f_, ORDER) or d["chunk"] != CHUNK \
                or d["noise_eps"] != NOISE_EPS or not d["check_b"] or not d["y_default"] or d["rule"] != "PQ3" \
                or d["row_label"] != "3Fo (Q_D)" or d.get("quadrature_rule") != "log" \
                or d.get("split", {}).get("parts") != NEW[f_]:
            raise SystemExit(f"{f.name} is not rule PQ3's row at Omega_F = {f_}")
        rows[(OMEGA, f_, ORDER)] = d
    return rows


def power_law(va, vb, vc, f):
    """The law V = V_inf + c F^-p through F-2, F-1, F (values va, vb, vc): dict with rho, p, c, tail |c| F^-p,
    limit; p, c, tail and limit None if not formed (steps of different sign, or rho at or above the limit)."""
    d1, d2 = vb - va, vc - vb
    rho = abs(d2 / d1) if d1 else math.inf
    out = {"D_prev": d1, "D": d2, "rho": rho, "p": None, "c": None, "tail": None, "limit": None}
    lim = math.log(f / (f - 1)) / math.log((f - 1) / (f - 2))
    if not (d1 * d2 > 0 and rho < lim):
        return out

    def ratio(q):
        return (f**-q - (f - 1)**-q) / ((f - 1)**-q - (f - 2)**-q)

    lo, hi = 1e-9, 60.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if ratio(mid) > rho:
            lo = mid
        else:
            hi = mid
    p = 0.5 * (lo + hi)
    c = d2 / (f**-p - (f - 1)**-p)
    out.update(p=p, c=c, tail=abs(c) * f**-p, limit=vc - c * f**-p)
    return out


def apply_rule(known, new, pq2_value, sha_ok):
    """known: PQ2's six rows (pq2.load_rows); new: this rule's two rows; pq2_value: PQ2's value file's 'result';
    sha_ok: known_files_ok()."""
    same_v6 = pq2_value["value"] == known[(10, 6, 8)]["row"]["row"]
    checks = {"(0) known files, parts": (bool(all(sha_ok.values()) and same_v6),
                                         "SHA-256 as pinned: " + ", ".join(f"{k} {'yes' if v else 'NO'}"
                                                                           for k, v in sha_ok.items())
                                         + f"; PQ2's value is its row V(10, 6, 8): {same_v6}")}
    for name, (passed, detail) in pq2.global_checks(new).items():
        if name.startswith("(4)"):
            worst = max(d["form"]["checkC_rel"] for d in new.values())
            passed, detail = worst <= 1e-3, f"max relative difference {worst:.1e} (order 8)"
        if name.startswith("(6)"):
            refs_ok = all((d.get("reference_file") or "").startswith("ps3_rows/") for d in new.values())
            passed = bool(passed and refs_ok)
            detail += "; references: " + ", ".join(str(d.get("reference_file")) for d in new.values())
        checks[name] = (bool(passed), detail)
    formed = all(p for p, _ in checks.values())
    v = {f: known[(10, f, 8)]["row"]["row"] for f in (4, 5, 6)}
    v.update({f: new[(10, f, 8)]["row"]["row"] for f in (7, 8)})
    vp = {f: new[(10, f, 8)]["row"]["row_plain"] for f in (7, 8)}
    d = {f: v[f] - v[f - 1] for f in (5, 6, 7, 8)}
    v6, u6 = pq2_value["value"], pq2_value["u"]
    law8 = power_law(v[6], v[7], v[8], 8)
    law7 = power_law(v[5], v[6], v[7], 7)
    law6 = power_law(v[4], v[5], v[6], 6)
    t1 = bool(d[7] * d[6] > 0 and d[8] * d[6] > 0 and abs(d[8]) < abs(d[7]) < abs(d[6]))
    t2 = bool(law8["limit"] is not None and abs(law8["limit"] - v6) <= u6)
    verdict = "not formed" if not formed else ("holds" if t1 and t2 else "fails")
    # PQ2's law continued: its forecast of D7 and D8
    fc = {}
    if law6["p"] is not None:
        p6, c6 = law6["p"], law6["c"]
        fc = {"D7": c6 * (7**-p6 - 6**-p6), "D8": c6 * (8**-p6 - 7**-p6)}
    # the value
    rho = law8["rho"]
    geo = abs(d[8]) * rho / (1 - rho) if rho < 1 else math.inf
    no_law = d[7] * d[8] > 0 and law8["p"] is None
    basis = None if no_law else max(2 * abs(d[8]), geo, law8["tail"] or 0.0)
    state = 4 * abs(known[(10, 6, 8)]["row"]["row"] - known[(8, 6, 8)]["row"]["row"])
    quad = 2 * abs(known[(6, 2, 10)]["row"]["row"] - known[(6, 2, 8)]["row"]["row"])
    noise = abs(new[VALUE_ROW]["row"]["row_noise"] - v[8])
    value = v[8]
    u = (basis + state + quad + noise) if basis is not None else None
    neg = all(r["form"]["T"] < 0 and r["form"]["T_plain"] < 0 for r in new.values())
    d8p = vp[8] - vp[7]
    c7 = bool(neg and rho < 1)
    c8 = bool(abs(d[8]) < abs(d8p) and noise <= 0.01 * abs(value))
    c9 = bool(u is not None and value - u <= PLAIN_BOUND)
    checks["(7) negative, rho < 1"] = (c7, f"T, T_plain < 0 in both new rows: {neg}; rho_8 = {rho:.3f}")
    checks["(8) helps, noise small"] = (c8, f"|D8| {abs(d[8]):.2e} against plain {abs(d8p):.2e}; noise "
                                            f"{noise:.1e} against 1 % of |value| {0.01 * abs(value):.1e}")
    checks["(9) below the plain bound"] = (c9, "value - u = " + ("none" if u is None else f"{value - u:.12f}")
                                           + f" against PS6's plain (10, 11, 8) row {PLAIN_BOUND:.12f}")
    ok = all(p for p, _ in checks.values()) and basis is not None
    ra = None
    if ok:
        ra = "consistent" if abs(value - v6) <= u + u6 else "inconsistent"
    use = bool(ok and (u < u6 or verdict == "fails"))
    result = {"test": verdict, "T1": t1, "T2": t2, "value": value if ok else None, "u": u if ok else None,
              "candidate_value": value, "candidate_u": u,
              "u_parts": {"basis": basis, "state": state, "quadrature": quad, "noise": noise},
              "rows": {str(f): v[f] for f in (4, 5, 6, 7, 8)}, "rows_plain_new": {str(f): vp[f] for f in (7, 8)},
              "steps": {str(f): d[f] for f in (5, 6, 7, 8)}, "D8_plain": d8p,
              "law_678": law8, "law_567": law7, "law_456": law6, "pq2_law_forecast": fc,
              "corrections": {str(f): r["form"]["correction"] for (_, f, _), r in new.items()},
              "pq2_value": v6, "pq2_u": u6, "minus_pq2": value - v6, "RA": ra, "use_allowed": use,
              "u_below_pq2": bool(ok and u < u6)}
    lines = ["Rule PQ3: a test of PQ2's tail (the 3F^o (Q_D) spin row of 2^3P) by rows at Omega_F = 7 and 8, and a "
             "value at Omega_F = 8 (estimates)", "", "Checks:"]
    for name, (passed, detail) in checks.items():
        lines.append(f"  {name}: {'pass' if passed else 'FAIL'} ({detail})")
    lines += ["", "Rows (10, Omega_F, 8), transformed (F = 4, 5, 6 PQ2's; 7, 8 this rule's):"]
    for f in (4, 5, 6, 7, 8):
        extra = f" | plain {vp[f]:.12f}" if f in vp else ""
        step = f" | step {d[f]:+.3e}" if f in d else ""
        lines.append(f"    F = {f}: {v[f]:.12f}{step}{extra}")

    def law_text(name, law):
        if law["p"] is None:
            return f"  law through {name}: rho {law['rho']:.3f}, not formed"
        return (f"  law through {name}: rho {law['rho']:.3f}, p {law['p']:.3f}, tail {law['tail']:.3e}, "
                f"limit {law['limit']:.12f}")

    lines += [law_text("4, 5, 6 (PQ2's)", law6), law_text("5, 6, 7", law7), law_text("6, 7, 8", law8)]
    if fc:
        lines.append(f"  PQ2's law continued: D7 {fc['D7']:+.3e} (row {d[7]:+.3e}), D8 {fc['D8']:+.3e} "
                     f"(row {d[8]:+.3e})")
    lines += ["", f"Test of PQ2's tail: T1 (steps keep falling) {t1}; T2 (limit through 6, 7, 8 inside PQ2's "
                  f"{v6:.12f} +- {u6:.2e}) {t2}",
              f"  => test: {verdict}", ""]
    parts = ", ".join(f"{k} {'none' if x is None else f'{x:.2e}'}" for k, x in result["u_parts"].items())
    cu = "none" if u is None else f"{u:.2e}"
    lines.append(f"Value: candidate {value:.12f}, u {cu} ({parts})")
    verdict_v = "no value" if result["value"] is None else f"value {value:.12f}, u {u:.2e}"
    lines.append(f"  => 3Fo (Q_D): {verdict_v}")
    lines.append(f"  RA: PQ3 - PQ2 = {value - v6:+.3e} (PQ2 {v6:.12f}, u {u6:.2e}): "
                 + (ra if ra else "not formed (no value)"))
    lines.append("  Use clause: " + ("met, a later rule may put PQ3's row in place of PQ2's" if use
                                     else "not met, PQ2's row stays in use"))
    return {"rule": "PQ3", "checks": {k: [bool(x), dd] for k, (x, dd) in checks.items()}, "row": "3Fo (Q_D)",
            "result": result}, "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("part")
    p.add_argument("--omega-f", type=int, required=True)
    p.add_argument("--index", type=int, required=True)
    m = sub.add_parser("merge")
    m.add_argument("--omega-f", type=int, required=True)
    sub.add_parser("value")
    args = ap.parse_args(argv)
    if args.cmd == "part":
        print(run_part(args.omega_f, args.index))
    elif args.cmd == "merge":
        print(run_merge(args.omega_f))
    else:
        sha = known_files_ok()
        if not all(sha.values()):
            raise SystemExit(f"rule PQ3: a known file differs from its pinned SHA-256: {sha}")
        known = pq2.load_rows()
        pq2_value = json.loads(pq2.VALUE_FILE.read_text())["result"]
        data, text = apply_rule(known, load_new_rows(), pq2_value, sha)
        VALUE_FILE.write_text(json.dumps(data, indent=1) + "\n")
        OUTPUT_FILE.write_text(text)
        print(text, end="")


if __name__ == "__main__":
    main()
