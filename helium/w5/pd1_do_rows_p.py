#!/usr/bin/env python3
"""Task W5, run 88: the two D^o spin rows of PYP21 Table 3 for helium 2^3P, 3D^o (Q_B) and 1D^o (Q_C), by PT1's
transformed sum with run 87's tool, rule PD1 (estimates).

    python helium/w5/pd1_do_rows_p.py rows --omega 10 --omega-d 6 --n 8   # writes pd1_rows/pd1_O10_D6_n8.json
    python helium/w5/pd1_do_rows_p.py value     # rule PD1 on pd1_rows/*.json and the three known rows (below)

What is computed: do_transformed_p.py (run 87, 448d13e; its docstring has the identity, the normalization and the
built-in checks A to F). The rows are rule PS1's 1D^o (Q_C) row and rules PS1's and PS7's 3D^o (Q_B) row
(ps1_spin_rows_p.py, ps7_do_rows_p.py): (f/pi) (1/2)[Q' x Q + Q x Q'], f = 2/3 (3D^o) and 1/3 (1D^o), each
entering E_SE^sec once; the same state, families, basis, quadrature and conventions. Only the way the second-order
sum is taken differs: PS1's and PS7's are plain sums (the rows in use: PS7's 3D^o -0.001059056158, u 5.71e-5, a
power-law tail with p = 0.93; PS1's 1D^o -0.000198981, u 1.42e-5, four times the last step), this is PT1's
transformed sum with u the symmetric traceless part of PT1's own u tensor (NOTES 96b), as rules PQ1 and PQ2 did
for the 3P^o and 3F^o (Q_D) rows.

RULE PD1 (written and pushed before any of its production rows; PREREGISTRATION.md section 2; PQ2's form, for two
rows at once):
  - Production rows, fixed now: do_transformed_p.row with quadrature ea_prime.log_rule, double precision, prec 512,
    chunk 1500, noise size 1e-13 (the tool's seeds, 20261231 for 3D^o and 20261232 for 1D^o), check D's y PT1's
    (pt_transformed_p.Y_SEED), check B on, at (Omega of the state, Omega_D, quadrature order) =
        (10, 4, 8), (10, 5, 8), (10, 6, 8)      (the D^o sequence at the value's state),
    each in a process of its own, one thread each. No row of PD1 exists when this rule is pushed.
  - Known rows, taken as committed (not production rows; their numbers were known when this rule was written):
    run 87's trials by the same tool, unchanged since (448d13e), in do_trials/ (37ddf83), each pinned by its
    SHA-256 below:
        (8, 6, 8)   for the state step against (10, 6, 8) (PS1's and PQ2's kind of pair);
        (6, 4, 8) and (6, 4, 10)   for the quadrature order (PS1's pair).
    So the lower row of the state step, and the whole quadrature term, are known in advance (NOTES 96c: the
    transformed rows change by +4.0e-11 (3D^o) and +1.5e-13 (1D^o) from order 8 to 10). Making them again would
    repeat them (the tool is deterministic) and cost about 55 minutes of the run's four cores.
  - Each row (3D^o and 1D^o) separately:
      value: the transformed row V(10, 6, 8);
      u, added linearly:
        the basis term, the largest of: twice |D6| (D6 = V(10, 6, 8) - V(10, 5, 8)); the geometric tail
          |D6| rho/(1 - rho), rho = |D6/D5|, D5 = V(10, 5, 8) - V(10, 4, 8); and, when D5 and D6 have the same
          sign, the power tail |c| 6^-p of V = V_inf + c Omega_D^-p through the rows at Omega_D = 4, 5, 6 (PQ2's
          formula; if no p > 0 fits, that is if rho >= ln(6/5)/ln(5/4) = 0.8171, that row gets no value);
        the state term: 4 |V(10, 6, 8) - V(8, 6, 8)| (PS1's, PS3's and PQ2's 1/Omega judgment for a step of two);
        the quadrature term: twice |V(6, 4, 10) - V(6, 4, 8)|;
        the noise term: |row from the perturbed vectors - row| at (10, 6, 8);
        half the asymmetry |(f/pi)(Q' x Q - Q x Q')| / 2 at (10, 6, 8) (PS1's and PS7's term; the tool
          symmetrizes, so it is zero up to rounding).
  - Checks. If any of (0) to (6) fails, neither row gets a value; if (7) or (8) fails for a row, that row gets no
    value:
    (0) the three known rows' files have the SHA-256 recorded here, and every row (production and known) is the
        tool's row at its size with the settings above;
    (1) the quadrature gives the state's norm, |norm_ratio - 1| <= 1e-6, in every row;
    (2) check A: the unit source tensors by the tool's term formula equal ps_sources.unit_tensors' to 1e-12
        (relative), every row;
    (3) check B: the source vectors by the two projections, max |difference| <= 1e-10 x their scale, both families,
        every row;
    (4) check C: s_g by the Laplacian and the kinetic routes, max |difference| <= 1e-3 x the scale of s_g in the
        rows of order 8 and <= 1e-4 x in the row of order 10, both families (PT1's, PQ1's and PQ2's limits);
    (5) check D: with u = sum y_m B_m, s_g equals (H - E S) y (factor 1 for the D^o families) to 1e-4 relative and
        the transformed form equals the plain form to 1e-3 relative (of |T_y| + |its correction|), both families,
        every row (PQ2's limits);
    (6) check E: in the three known rows the plain rows equal PS1's committed plain rows at the same
        (Omega, Omega_D, order) to 1e-12, both families (this tests the normalization; the three production rows
        have no committed plain row at their sizes: PS1's and PS7's D^o rows at Omega = 10 start at Omega_D = 8);
    per row:
    (7) the diagonal forms Q x Q and Q' x Q', transformed and plain, are negative in every row (G is negative
        definite on each D^o family, whose states lie above 2^3P) and, at the state Omega = 10, do not rise from
        Omega_D = 4 to 5 to 6 by more than 1e-10 of their size (the bases are nested and the corrections do not
        depend on the basis, so each basis sum of a negative-definite form can only fall as the basis grows); and
        rho < 1;
    (8) |D6| is smaller than the plain rows' |D6| (the transformation helps), and the noise term is at most 1 % of
        |value|.
    No plain-bound check (PQ2's (9)): the rows are cross forms, which no variational bound covers (NOTES 96d).
    A rule that gives no value is not changed afterwards; a new rule would say which rows it knew.
  - Reading RA, not a check: per row, PD1's value against the row in use (3D^o: PS7's, ps7_value.json; 1D^o:
    PS1's, ps1_value.json): 'consistent' if they differ by at most the sum of their u, else 'inconsistent'.
  - Reading RB, not a check: per row, the steps of the four unit forms T(N, N), T(N, E), T(E, E) of the
    transformed and plain sums at Omega = 10 (NOTES 96d: in the 3D^o row only T(E, E) still converges slowly).
  - Use: for each row separately: if PD1 gives that row a value and its u is below the u of the row in use (PS7's
    5.71e-5 for 3D^o, PS1's 1.42e-5 for 1D^o), a later rule, pushed before its values, may put PD1's value and u
    in place of that row in the 2^3P assembly (S_spin, entering once, as PS7's and PS1's), whatever RA reads; it
    must report RA. Otherwise the row in use stays.
  - Forecast (from run 87's trials at state Omega = 6 and 8, not a check): checks (0) to (8) pass for both rows;
    3D^o: V(10, 6, 8) between -0.0010960 and -0.0010945, D5 near -2.0e-5, D6 near -8.7e-6, rho 0.35 to 0.55, the
    basis term (twice |D6|) the largest part, u between 1.2e-5 and 3e-5, below PS7's 5.71e-5, RA 'consistent';
    1D^o: V(10, 6, 8) between -0.0002112 and -0.0002106, rho 0.4 to 0.7, the basis and state terms of the same
    size, u between 2e-7 and 1.5e-6, far below PS1's 1.42e-5, RA 'consistent' (the trials lie 1.2e-5 below PS1's
    row, whose u is 1.42e-5, so this is the reading most at risk); RB: T(E, E) has the largest steps of the 3D^o
    unit forms; each row in under 30 minutes with the others beside it (run 87's probe: about 25 minutes for
    (10, 6, 8) on one thread).

Not blind. Known when this rule was written: PS1's and PS7's plain D^o rows, values and u (NOTES 96a lists them),
PT1's, PT10's, PQ1's and PQ2's rows and values, run 87's tool, its six trials (NOTES 96c: among them the rows at
(8, 6, 8), (6, 4, 8) and (6, 4, 10) that this rule takes, and the sequence (6, 4 to 6, 8) at a smaller state) and
its timing probes (96e), and the per-term table's output (table_w5_output.txt), which prints the printed D^o rows of
Table 3 and their comparisons with PS7's and PS1's rows; it was not opened in this run. No printed value enters
this rule. The comparison with the printed rows is left to the per-term table, after a later rule puts a row in
use.
"""

import argparse
import hashlib
import json
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import do_transformed_p as do  # noqa: E402

ROWS_DIR = HERE / "pd1_rows"
TRIALS_DIR = HERE / "do_trials"
VALUE_FILE = HERE / "pd1_value.json"
OUTPUT_FILE = HERE / "pd1_value_output.txt"
PS7_VALUE_FILE = HERE / "ps7_value.json"
PS1_VALUE_FILE = HERE / "ps1_value.json"
SEQUENCE = ((10, 4, 8), (10, 5, 8), (10, 6, 8))
STATE_PAIR = ((8, 6, 8), (10, 6, 8))
ORDER_PAIR = ((6, 4, 10), (6, 4, 8))
PRODUCTION = SEQUENCE
KNOWN = {(8, 6, 8): "cb399e0e1748753facd2db92cd8fc09475a3fe7710edcf9e3d4bc8da2591e803",
         (6, 4, 8): "ff8c2723b9a1a26917de678eabb72fd7e007d1c8ccede7714147ac99c82d3df9",
         (6, 4, 10): "61cbbf7600e150040fcc3212a53743935d0b3d0f719008a1d8c3a957f5abcaf7"}
ALL = PRODUCTION + tuple(KNOWN)
VALUE_ROW = (10, 6, 8)
LABELS = ("3Do", "1Do")
IN_USE = {"3Do": "PS7", "1Do": "PS1"}
CHUNK = 1500
PREC = 512
NOISE_EPS = 1e-13
CHECK_E_LIMIT = 1e-12
MONOTONE_TOL = 1e-10
P_LIMIT = math.log(6 / 5) / math.log(5 / 4)
UNIT_NAMES = {"T(N,N)": (0, 0), "T(N,E)": (0, 1), "T(E,E)": (1, 1)}


def row_file(key):
    return ROWS_DIR / f"pd1_O{key[0]}_D{key[1]}_n{key[2]}.json"


def known_file(key):
    return TRIALS_DIR / f"do_O{key[0]}_D{key[1]}_n{key[2]}.json"


def run_row(omega, omega_d, n, out=None):
    key = (omega, omega_d, n)
    if key not in PRODUCTION:
        raise SystemExit(f"{key} is not a production row of rule PD1")
    out = pathlib.Path(out) if out else row_file(key)
    if out.exists():
        raise SystemExit(f"{out} exists already; rule PD1 makes each production row once")
    data = do.row(omega, omega_d, n=n, chunk=CHUNK, prec=PREC, noise_eps=NOISE_EPS, check_b=True)
    data["quadrature_rule"] = data.pop("rule")           # 'log': ea_prime.log_rule
    data["rule"] = "PD1"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(data, indent=1, default=float) + "\n")


def _settings_ok(d, key):
    return ((d["omega"], d["omega_d"], d["quadrature_n"]) == key and d["chunk"] == CHUNK
            and d["noise_eps"] == NOISE_EPS and d["check_b"] is True and d["y_default"] is True
            and d["state"] == "2^3P" and d["rows_label"] == "3Do (Q_B), 1Do (Q_C)"
            and set(d["rows"]) == set(LABELS) and set(d["forms"]) == set(LABELS))


def load_rows(directory=ROWS_DIR, trials=TRIALS_DIR, hashes=None):
    """The three production rows and the three known rows; a SystemExit if one is missing or not the row the rule
    names. Check (0)'s hashes are tested here and in global_checks."""
    hashes = KNOWN if hashes is None else hashes
    rows = {}
    for key in PRODUCTION:
        f = pathlib.Path(directory) / row_file(key).name
        if not f.exists():
            raise SystemExit(f"missing production row {f.name}: rule PD1 gives no value")
        d = json.loads(f.read_text())
        if not _settings_ok(d, key) or d.get("rule") != "PD1" or d.get("quadrature_rule") != "log":
            raise SystemExit(f"{f.name} is not the production row {key}")
        rows[key] = d
    for key in KNOWN:
        f = pathlib.Path(trials) / known_file(key).name
        if not f.exists():
            raise SystemExit(f"missing known row {f.name}: rule PD1 gives no value")
        raw = f.read_bytes()
        d = json.loads(raw)
        if not _settings_ok(d, key) or d.get("rule") != "log":
            raise SystemExit(f"{f.name} is not the known row {key}")
        d = dict(d, sha256=hashlib.sha256(raw).hexdigest(), sha256_expected=hashes[key])
        rows[key] = d
    return rows


def global_checks(rows):
    """Checks (0) to (6): name -> (passed, detail)."""
    out = {}
    bad = [k for k in KNOWN if rows[k].get("sha256") != rows[k].get("sha256_expected")]
    out["(0) rows"] = (not bad and all(_settings_ok(rows[k], k) for k in ALL),
                       "known rows' SHA-256 as recorded: " + ("yes" if not bad else f"no for {bad}"))
    worst = max(abs(d["norm_ratio"] - 1) for d in rows.values())
    out["(1) norm"] = (worst <= 1e-6, f"max |norm_ratio - 1| = {worst:.1e}")
    wa = max(d["checkA_rel"] for d in rows.values())
    out["(2) check A"] = (wa <= 1e-12, f"max relative difference {wa:.1e}")
    vals = [d["forms"][lb]["checkB_dev"] / d["forms"][lb]["checkB_scale"] for d in rows.values() for lb in LABELS]
    out["(3) check B"] = (max(vals) <= 1e-10, f"max relative difference {max(vals):.1e}")
    ok, worst8, worst10 = True, 0.0, 0.0
    for key, d in rows.items():
        for lb in LABELS:
            x = d["forms"][lb]["checkC_rel"]
            if key[2] == 8:
                worst8 = max(worst8, x)
                ok &= x <= 1e-3
            else:
                worst10 = max(worst10, x)
                ok &= x <= 1e-4
    out["(4) check C"] = (bool(ok), f"max relative difference {worst8:.1e} (order 8), {worst10:.1e} (order 10)")
    sg = max(d["forms"][lb]["checkD_sg_dev"] for d in rows.values() for lb in LABELS)
    tt = max(d["forms"][lb]["checkD_T_rel"] for d in rows.values() for lb in LABELS)
    out["(5) check D"] = (sg <= 1e-4 and tt <= 1e-3, f"s_g {sg:.1e}, transformed = plain {tt:.1e} (relative)")
    devs = [rows[k]["rows"][lb]["reference_plain_dev"] for k in KNOWN for lb in LABELS]
    have = all(x is not None for x in devs)
    worst_e = max(abs(x) for x in devs) if have else None
    out["(6) check E"] = (bool(have and worst_e <= CHECK_E_LIMIT),
                          f"committed PS1 rows found for the known rows: {have}; max |plain - committed| = "
                          + ("none" if worst_e is None else f"{worst_e:.1e}"))
    return out


def basis_term(v4, v5, v6):
    """PQ2's basis term in Omega_D: the term, rho, D5, D6, the power tail and p; the term is None if no power law
    fits."""
    d5, d6 = v5 - v4, v6 - v5
    rho = abs(d6 / d5) if d5 else math.inf
    geo = abs(d6) * rho / (1 - rho) if rho < 1 else math.inf
    power, p = None, None
    if d5 * d6 > 0:
        if rho >= P_LIMIT:
            return None, rho, d5, d6, None, None
        lo, hi = 1e-9, 60.0

        def ratio(q):
            return (6**-q - 5**-q) / (5**-q - 4**-q)

        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if ratio(mid) > rho:
                lo = mid
            else:
                hi = mid
        p = 0.5 * (lo + hi)
        power = abs(d6 / (6**-p - 5**-p)) * 6**-p
    return max(2 * abs(d6), geo, power or 0.0), rho, d5, d6, power, p


def in_use_rows():
    """The rows in use: PS7's 3D^o value and u, and PS1's 1D^o value and u."""
    d7 = json.loads(PS7_VALUE_FILE.read_text())
    d1 = json.loads(PS1_VALUE_FILE.read_text())
    return {"3Do": {"value": d7["value"], "u": d7["u"]},
            "1Do": {"value": d1["rows"]["1Do"]["value"], "u": d1["rows"]["1Do"]["u"]}}


def one_row(rows, lb, global_ok, in_use):
    v = {k: rows[k]["rows"][lb]["row"] for k in ALL}
    vp = {k: rows[k]["rows"][lb]["row_plain"] for k in ALL}
    basis, rho, d5, d6, power, p = basis_term(*(v[k] for k in SEQUENCE))
    d6p = vp[SEQUENCE[2]] - vp[SEQUENCE[1]]
    state = 4 * abs(v[STATE_PAIR[1]] - v[STATE_PAIR[0]])
    quad = 2 * abs(v[ORDER_PAIR[0]] - v[ORDER_PAIR[1]])
    rv = rows[VALUE_ROW]["rows"][lb]
    noise = abs(rv["row_noise"] - rv["row"])
    asym = 0.5 * abs(rv["asymmetry"])
    value = v[VALUE_ROW]
    u = (basis + state + quad + noise + asym) if basis is not None else None
    forms = ("QQ", "QpQp", "QQ_plain", "QpQp_plain")
    neg = all(rows[k]["rows"][lb][f] < 0 for k in ALL for f in forms)
    mono = True
    for f in forms:
        seq = [rows[k]["rows"][lb][f] for k in SEQUENCE]
        for a, b in zip(seq, seq[1:]):
            mono &= b - a <= MONOTONE_TOL * abs(a)
    c7 = bool(neg and mono and rho < 1)
    c8 = bool(abs(d6) < abs(d6p) and noise <= 0.01 * abs(value))
    checks = {"(7) diagonal forms, rho < 1": (c7, f"Q x Q, Q' x Q' (transformed, plain) < 0 in every row: {neg}; "
                                                  f"not rising in Omega_D at Omega = 10: {mono}; rho = {rho:.3f}"),
              "(8) helps, noise small": (c8, f"|D6| {abs(d6):.2e} against plain {abs(d6p):.2e}; noise {noise:.1e} "
                                             f"against 1 % of |value| {0.01 * abs(value):.1e}")}
    ok = bool(global_ok and c7 and c8 and basis is not None)
    ref = in_use[lb]
    diff = value - ref["value"]
    ra = ("consistent" if abs(diff) <= u + ref["u"] else "inconsistent") if ok else None
    use = bool(ok and u < ref["u"])
    rb = {}
    for name, (i, j) in UNIT_NAMES.items():
        for kind in ("T", "T_plain"):
            seq = [rows[k]["forms"][lb][kind][i][j] for k in SEQUENCE]
            rb[f"{name} {'transformed' if kind == 'T' else 'plain'}"] = [seq[1] - seq[0], seq[2] - seq[1]]
    return {"value": value if ok else None, "u": u if ok else None, "candidate_value": value, "candidate_u": u,
            "u_parts": {"basis": basis, "state": state, "quadrature": quad, "noise": noise, "half_asymmetry": asym},
            "power_tail": power, "p": p, "rho": rho, "D5": d5, "D6": d6, "D6_plain": d6p,
            "rows": {",".join(map(str, k)): v[k] for k in ALL},
            "rows_plain": {",".join(map(str, k)): vp[k] for k in ALL},
            "in_use_rule": IN_USE[lb], "in_use_value": ref["value"], "in_use_u": ref["u"], "minus_in_use": diff,
            "RA": ra, "u_below_in_use": use, "RB_unit_steps": rb}, checks


def apply_rule(rows, in_use=None):
    in_use = in_use_rows() if in_use is None else in_use
    checks = global_checks(rows)
    global_ok = all(p for p, _ in checks.values())
    results, row_checks = {}, {}
    for lb in LABELS:
        results[lb], row_checks[lb] = one_row(rows, lb, global_ok, in_use)
    lines = ["Rule PD1: the 3D^o (Q_B) and 1D^o (Q_C) spin rows of 2^3P by PT1's transformed sum (estimates)", "",
             "Checks (both rows):"]
    for name, (passed, detail) in checks.items():
        lines.append(f"  {name}: {'pass' if passed else 'FAIL'} ({detail})")
    for lb in LABELS:
        res = results[lb]
        lines += ["", f"{lb}: checks"]
        for name, (passed, detail) in row_checks[lb].items():
            lines.append(f"  {name}: {'pass' if passed else 'FAIL'} ({detail})")
        lines.append("  rows (Omega, Omega_D, order) -> transformed | plain")
        for k in ALL:
            kk = ",".join(map(str, k))
            tag = "" if k in PRODUCTION else "  (known row, do_trials/)"
            lines.append(f"    ({kk}): {res['rows'][kk]:.12f} | {res['rows_plain'][kk]:.12f}{tag}")
        pt_ = "none" if res["power_tail"] is None else f"{res['power_tail']:.2e} (p = {res['p']:.2f})"
        lines.append(f"  D5 = {res['D5']:.3e}, D6 = {res['D6']:.3e} (plain {res['D6_plain']:.3e}), "
                     f"rho = {res['rho']:.3f}, power tail {pt_}")
        parts = ", ".join(f"{k} {'none' if x is None else f'{x:.2e}'}" for k, x in res["u_parts"].items())
        cu = "none" if res["candidate_u"] is None else f"{res['candidate_u']:.2e}"
        lines.append(f"  candidate {res['candidate_value']:.12f}, u {cu} ({parts})")
        verdict = "no value" if res["value"] is None else f"value {res['value']:.12f}, u {res['u']:.2e}"
        lines.append(f"  => {lb}: {verdict}")
        lines.append(f"  RA: PD1 - {res['in_use_rule']} = {res['minus_in_use']:+.3e} ({res['in_use_rule']} "
                     f"{res['in_use_value']:.12f}, u {res['in_use_u']:.2e}): "
                     + (res["RA"] if res["RA"] else "not formed (no value)"))
        lines.append(f"  Use clause: u below {res['in_use_rule']}'s u: "
                     + (f"yes, a later rule may put PD1's {lb} row in use" if res["u_below_in_use"]
                        else f"no, {res['in_use_rule']}'s row stays in use"))
        lines.append("  RB (unit forms' steps at Omega = 10, Omega_D 4 -> 5 -> 6; a reading):")
        for name, (a, b) in res["RB_unit_steps"].items():
            lines.append(f"    {name}: {a:+.3e}, {b:+.3e}")
    lines.append("")
    lines.append("Every number here is an estimate. No printed value is used or compared here.")
    all_checks = {k: [bool(x), d] for k, (x, d) in checks.items()}
    for lb in LABELS:
        for k, (x, d) in row_checks[lb].items():
            all_checks[f"{lb} {k}"] = [bool(x), d]
    known = {",".join(map(str, k)): {"file": f"do_trials/{known_file(k).name}", "sha256": rows[k].get("sha256")}
             for k in KNOWN}
    return {"rule": "PD1", "rows_label": "3Do (Q_B), 1Do (Q_C)", "checks": all_checks, "known_rows": known,
            "result": results}, "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("rows")
    r.add_argument("--omega", type=int, required=True)
    r.add_argument("--omega-d", type=int, required=True)
    r.add_argument("--n", type=int, required=True)
    r.add_argument("--out")
    sub.add_parser("value")
    args = ap.parse_args(argv)
    if args.cmd == "rows":
        run_row(args.omega, args.omega_d, args.n, args.out)
    else:
        data, text = apply_rule(load_rows())
        VALUE_FILE.write_text(json.dumps(data, indent=1) + "\n")
        OUTPUT_FILE.write_text(text)
        print(text, end="")


if __name__ == "__main__":
    main()
