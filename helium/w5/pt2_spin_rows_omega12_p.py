#!/usr/bin/env python3
"""Task W5, run 67: rule PT2, the 3P^o (Q_B) and 1P^o (Q_C) spin rows of PYP21 Table 3 for helium 2^3P by rule
PT1's transformed sum one state basis further, at Omega = 12 (every number from it is an **estimate**).

    OMP_NUM_THREADS=2 python helium/w5/pt2_spin_rows_omega12_p.py row     # the production row (12, 8)
    python helium/w5/pt2_spin_rows_omega12_p.py value                     # rule PT2, applied once

Why. Rule PT1 (W5 run 44) gave the 3P^o (Q_B) row -0.015961474493, u 1.29e-4, from rows at Omega = 6, 8, 10
(order 8). Its u is twice its last step (2 |D10|, D10 = -6.47e-5, variant 'full'), and it is now the largest of the
seven pieces of u(S_spin(2^3P)) (NOTES 75c, 75g, 75k). One more state basis, Omega = 12, gives a third step. PT1's
rows took 398 s (Omega = 6), 701 s (8) and 874 s (10), most of it in the quadrature (370, 622, 677 s); the exact
matrices grow about as N^3 (10, 34, 98 s for N = 168, 330, 572), which puts the matrices at Omega = 12 near 6 minutes
and the whole row near 20 to 40 minutes on two threads. PS1 has no row at Omega = 12, so PT1's check E (the plain
rows equal PS1's committed plain rows at the same basis) cannot be made there; this rule says what replaces it.

What is computed. Exactly rule PT1's row (pt_transformed_p.row with PT1's settings: quadrature ea_prime.log_rule,
double precision, chunk 1500, noise size 1e-13 with seed 20261231, check D's y from seed 20261230, check B on),
imported unchanged, at Omega = 12. Only the state basis is new.

RULE PT2 (written and pushed before its production row; PREREGISTRATION.md section 2; PT1's form):
  - Production row (Omega, order), fixed now; nothing else counts: (12, 8). Once, with a host record, the thread
    count and the process's peak memory. PT1's committed rows (6, 8), (8, 8), (10, 8) and (6, 10) are read, not
    rerun.
  - Value of each row (3P^o, 1P^o): the transformed row at (12, 8) of the variant with the smaller u below (for
    1P^o the variants are the same: 'nuclear' is used, as in PT1); the other variant is recorded with its u.
  - u of each row and variant, added linearly:
      the basis term, the largest of: twice |D12| (D12 = V(12, 8) - V(10, 8)); the geometric tail
        |D12| rho/(1 - rho), rho = |D12/D10|, D10 = V(10, 8) - V(8, 8); and, when D10 and D12 have the same sign,
        the power tail |c| 12^-p of V = V_inf + c Omega^-p through the rows at Omega = 8, 10, 12
        (ps3_fo_rows_p.power_tail, unchanged; if no p > 0 fits, that is if rho >= ln(12/10)/ln(10/8) = 0.8171,
        the variant has no value);
      the quadrature term: PT1's, carried unchanged (twice |V(6, 10) - V(6, 8)| of the same variant and row,
        measured at Omega = 6; not measured again here);
      the noise term: |row from the perturbed vectors - row| at (12, 8);
      half the |asymmetry| at (12, 8).
  - Checks; if (1) to (6) fail, the rule gives no value for either row; if (7) or (8) fails for a variant, that
    variant has no value; if (9) fails, the row has no value:
    (1) to (5): PT1's checks (1) to (5) (pt1_spin_rows_p.global_checks, unchanged) on the production row: the
        norm to 1e-6; check A to 1e-12; check B to 1e-10; check C to 1e-3 (order 8); check D (s_g to 1e-4, the
        transformed sum equal to the plain sum to 1e-3 of the forms' scale);
    (6) in place of PT1's check E, which needs a PS1 row at the same basis: (a) pt1_value.json is rule PT1's,
        its six checks pass and both its rows have a value; (b) PT1's committed rows (8, 8) and (10, 8), read
        through PT1's loader, give exactly the transformed and plain rows that PT1's value file records for both
        variants and both rows; (c) the production row has PT1's chunk, noise size and check B setting, the
        state 2^3P at Omega = 12 and more basis functions than PT1's (10, 8) row; (d) the plain sum continues
        PT1's plain sequence: for both rows, D12_plain = plain(12, 8) - plain(10, 8) has the sign of D10_plain
        and |D12_plain| < |D10_plain|. This is weaker than check E: it does not test the plain sum against an
        independent code path at Omega = 12; PT1's check E did so at Omega = 6, 8 and 10 with this code, and
        only the basis size is new;
    (7) for each variant, at (12, 8): the transformed forms satisfy Cauchy-Schwarz, (Q' x Q)^2 <= (Q x Q)(Q' x Q'),
        and Q x Q, Q' x Q' < 0; and rho < 1 (the steps shrink);
    (8) for each variant: |D12| is smaller than the plain row's |D12_plain| (the transformation helps), and the
        noise term and half the asymmetry are each at most 1 % of |value|;
    (9) for 3P^o, if both variants have a value: they agree within the sum of their u.
    A rule that gives no value is not changed afterwards.
  - As information (no part of the value or u): D12, rho and the power exponent beside PT1's; the change of value
    and u from PT1's; the plain rows' D12_plain.
  - Use: PT2 changes no total or table itself. If it gives a value for a row, a later rule, pushed before its
    values, may put PT2's value and u in place of PT1's for that row in the 2^3P assembly (S_spin: the 3P^o (Q_B)
    and 1P^o (Q_C) rows, each counted once, as rule S11 put PT1's there), and the per-term table may then list
    PT2's rows in place of PT1's. If PT2 gives no value for a row, PT1's stays the one in use.
  - Forecast, written now and not part of the rule: the row in 20 to 45 minutes on two threads and under 8 GB;
    checks (1) to (8) pass; for 3P^o 'full', D12 negative with rho between 0.25 and 0.75 (PT1's D10/D8 was 0.388),
    so V(12, 8) between -0.016010 and -0.015975, and u between 3e-5 and 1.3e-4, most likely near 6e-5, set by
    2 |D12| or by the power tail; 'full' again the variant with the smaller u; for 1P^o, |D12| below 1e-7 and u
    below 3e-7. Check (9) is the uncertain one, about even odds: PT1's two 3P^o variants differed by 5.2e-4 against
    u 6.7e-4 ('nuclear', its power tail at p = 0.91) + 1.3e-4 ('full'). If 'nuclear' keeps p = 0.91, its step ratio
    through Omega = 8, 10, 12 is 0.68, its u stays near 5.7e-4 and (9) passes; if its exponent rises (to about 1.5,
    a ratio near 0.6, as the 3F^o row's exponent rose in PS3 to PS6), its u falls to about 2.7e-4 while the gap
    closes only by |D12(nuclear)| - |D12(full)|, about 6e-5, and (9) fails: then the 3P^o row has no value. A test
    on made-up steps (ratios 0.60 and 0.46, written before the push) gave exactly that failure.

Not blind. Known when this rule was written: PT1's rows, value, u and output (both variants, both rows, plain and
transformed); PS1's plain rows at Omega = 6, 8, 10; the printed rows (3P^o -0.008025, 1P^o -0.028515) and M3's
reading; that PT1's rows agree with twice the printed values in the per-term table (table_w5.py); rule S17's values
(this run). No row at Omega = 12 of PT1's code had been formed before this rule was pushed.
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
import ps3_fo_rows_p as ps3  # noqa: E402  (rule PS3: the power tail and the host record, unchanged)
import pt1_spin_rows_p as pt1  # noqa: E402  (rule PT1: its settings, loader and checks (1) to (5), unchanged)

VALUE_ROW = (12, 8)
PRODUCTION = (VALUE_ROW,)
PREV = ((8, 8), (10, 8))  # PT1's committed rows that complete the sequence
LABELS = pt1.LABELS  # ("3Po", "1Po")
VARIANTS = ("nuclear", "full")
P_LIMIT = math.log(12 / 10) / math.log(10 / 8)
ROWS_DIR = HERE / "pt2_rows"
VALUE_FILE = HERE / "pt2_value.json"
OUTPUT_FILE = HERE / "pt2_value_output.txt"
PT1_CHECKS = ("(1) norm", "(2) check A", "(3) check B", "(4) check C", "(5) check D", "(6) check E")


def row_file(key, directory=ROWS_DIR):
    return pathlib.Path(directory) / f"pt2_O{key[0]}_n{key[1]}.json"


def run_row(omega=VALUE_ROW[0], n=VALUE_ROW[1], directory=ROWS_DIR, log=print):
    key = (omega, n)
    if key not in PRODUCTION:
        raise SystemExit(f"{key} is not the production row of rule PT2")
    f = row_file(key, directory)
    if f.exists():
        raise SystemExit(f"{f} exists: rule PT2's row is never rerun")
    f.parent.mkdir(parents=True, exist_ok=True)
    host = ps3.host_record()
    data = pt1.pt.row(omega, n=n, chunk=pt1.CHUNK, noise_eps=pt1.NOISE_EPS, check_b=True, log=log)  # PT1's row code
    data["rule"] = "PT2"
    data["host"] = host
    data["threads"] = os.environ.get("OMP_NUM_THREADS")
    data["peak_rss_kB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    f.write_text(json.dumps(data, indent=1, default=float) + "\n")
    return f


def load_rows(directory=ROWS_DIR):
    f = row_file(VALUE_ROW, directory)
    if not f.exists():
        raise SystemExit(f"missing production row {f.name}: rule PT2 gives no value")
    d = json.loads(f.read_text())
    if (d["omega"], d["quadrature_n"]) != VALUE_ROW or d.get("rule") != "PT2":
        raise SystemExit(f"{f.name} is not the production row {VALUE_ROW} of rule PT2")
    return {VALUE_ROW: d}


def load_inputs():
    """PT1's value file and its four committed rows (through PT1's loader, unchanged)."""
    return json.loads(pt1.VALUE_FILE.read_text()), pt1.load_rows()


def basis_term(v8, v10, v12):
    """The basis term, rho, D10, D12, the power tail and p; the term is None if no power law fits."""
    d10, d12 = v10 - v8, v12 - v10
    rho = abs(d12 / d10) if d10 else math.inf
    geo = abs(d12) * rho / (1 - rho) if rho < 1 else math.inf
    power, p = None, None
    if d10 * d12 > 0:
        if rho >= P_LIMIT:
            return None, rho, d10, d12, None, None
        power, p = ps3.power_tail((8, 10, 12), (v8, v10, v12))
        if power is None:
            return None, rho, d10, d12, None, None
    return max(2 * abs(d12), geo, power or 0.0), rho, d10, d12, power, p


def input_checks(new, pt1_value, pt1_rows):
    """Check (6), the part that replaces PT1's check E: name -> (passed, detail)."""
    out = {}
    c = pt1_value.get("checks", {})
    ok_a = (pt1_value.get("rule") == "PT1" and sorted(c) == sorted(PT1_CHECKS) and all(c[k][0] is True for k in c)
            and all(pt1_value["rows"][lab]["value"] is not None for lab in LABELS))
    out["(6a) PT1's file"] = (bool(ok_a), "rule PT1, its six checks pass, both rows have a value")
    ok_b = True
    for lab in LABELS:
        for var in VARIANTS:
            rec = pt1_value["rows"][lab]["variants"][var]
            for k in PREV:
                kk = f"{k[0]},{k[1]}"
                r = pt1_rows[k]["rows"][var][lab]
                ok_b = ok_b and rec["rows"][kk] == r["row"] and rec["rows_plain"][kk] == r["row_plain"]
    out["(6b) PT1's committed rows"] = (bool(ok_b), "rows (8, 8) and (10, 8) are those of PT1's value file")
    q = pt1_rows[(10, 8)]
    ok_c = (new["chunk"] == pt1.CHUNK and new["noise_eps"] == pt1.NOISE_EPS and new["check_b"] is True
            and new["state"] == "2^3P" and new["omega"] == 12 and new["N"] > q["N"])
    out["(6c) settings"] = (bool(ok_c), f"chunk {new['chunk']}, noise {new['noise_eps']}, check B {new['check_b']}, "
                                        f"N {new['N']} (PT1's Omega = 10: {q['N']})")
    ok_d, det = True, []
    for lab in LABELS:
        p8 = pt1_rows[(8, 8)]["rows"]["full"][lab]["row_plain"]
        p10 = pt1_rows[(10, 8)]["rows"]["full"][lab]["row_plain"]
        p12 = new["rows"]["full"][lab]["row_plain"]
        d10p, d12p = p10 - p8, p12 - p10
        ok_d = ok_d and d10p * d12p > 0 and abs(d12p) < abs(d10p)
        det.append(f"{lab}: D10_plain {d10p:+.3e}, D12_plain {d12p:+.3e}")
    out["(6d) the plain sum continues"] = (bool(ok_d), "; ".join(det))
    return out


def variant_value(new, pt1_rows, pt1_value, variant, lab):
    r = {**{k: pt1_rows[k]["rows"][variant][lab] for k in PREV}, VALUE_ROW: new["rows"][variant][lab]}
    v = {k: r[k]["row"] for k in r}
    vp = {k: r[k]["row_plain"] for k in r}
    basis, rho, d10, d12, power, p = basis_term(v[(8, 8)], v[(10, 8)], v[VALUE_ROW])
    d12p = vp[VALUE_ROW] - vp[(10, 8)]
    quad = pt1_value["rows"][lab]["variants"][variant]["u_parts"]["quadrature"]
    noise = abs(r[VALUE_ROW]["row_noise"] - r[VALUE_ROW]["row"])
    asym = 0.5 * abs(r[VALUE_ROW]["asymmetry"])
    value = v[VALUE_ROW]
    x = r[VALUE_ROW]
    cs = x["QpQ"] ** 2 <= x["QQ"] * x["QpQp"] and x["QQ"] < 0 and x["QpQp"] < 0
    c7 = bool(cs and rho < 1)
    c8 = bool(abs(d12) < abs(d12p) and noise <= 0.01 * abs(value) and asym <= 0.01 * abs(value))
    ok = c7 and c8 and basis is not None
    u = (basis + quad + noise + asym) if basis is not None else None
    old = pt1_value["rows"][lab]["variants"][variant]
    return {"value": value if ok else None, "u": u if ok else None, "candidate_value": value, "candidate_u": u,
            "u_parts": {"basis": basis, "quadrature": quad, "noise": noise, "half_asymmetry": asym},
            "twice_step": 2 * abs(d12), "geometric_tail": abs(d12) * rho / (1 - rho) if rho < 1 else None,
            "power_tail": power, "p": p, "rho": rho, "D10": d10, "D12": d12, "D12_plain": d12p,
            "check7": c7, "check8": c8,
            "rows": {f"{k[0]},{k[1]}": v[k] for k in r}, "rows_plain": {f"{k[0]},{k[1]}": vp[k] for k in r},
            "pt1": {"candidate_value": old["candidate_value"], "candidate_u": old["candidate_u"], "rho": old["rho"],
                    "p": old["p"], "power_tail": old["power_tail"]}}


def apply_rule(rows, pt1_value, pt1_rows):
    """Rule PT2 on its row, PT1's value file and PT1's committed rows. Returns (result, text)."""
    new = rows[VALUE_ROW]
    checks = pt1.global_checks({VALUE_ROW: new})
    checks.pop("(6) check E")  # needs a PS1 row at the same basis; replaced by (6a) to (6d)
    checks.update(input_checks(new, pt1_value, pt1_rows))
    ok_all = all(p for p, _ in checks.values())
    values = {}
    for lab in LABELS:
        var = {name: variant_value(new, pt1_rows, pt1_value, name, lab) for name in VARIANTS}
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
    lines = ["Rule PT2 (W5 run 67): the 3P^o (Q_B) and 1P^o (Q_C) spin rows of 2^3P by PT1's transformed sum at "
             "Omega = 12 (estimates)", ""]
    lines.append(f"Production row (12, 8): N {new['N']}, {new['seconds']} s (matrices {new['seconds_matrices']} s, "
                 f"quadrature {new['seconds_quadrature']} s), threads {new.get('threads')}, peak "
                 f"{new.get('peak_rss_kB', 0) / 1e6:.2f} GB; PS1 reference at this basis: {new['ps1_reference_file']}")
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
                         f"((8,8) and (10,8): PT1's; (12,8): this rule's)")
            for kk in y["rows"]:
                lines.append(f"    ({kk}): {y['rows'][kk]:.12f} | {y['rows_plain'][kk]:.12f}")
            pt_ = "none" if y["power_tail"] is None else f"{y['power_tail']:.2e} (p = {y['p']:.2f})"
            o = y["pt1"]
            opt = "none" if o["power_tail"] is None else f"{o['power_tail']:.2e} (p = {o['p']:.2f})"
            lines.append(f"  D10 = {y['D10']:.3e}, D12 = {y['D12']:.3e} (plain {y['D12_plain']:.3e}), rho = "
                         f"{y['rho']:.3f}, power tail {pt_}; checks (7) {'pass' if y['check7'] else 'FAIL'}, "
                         f"(8) {'pass' if y['check8'] else 'FAIL'}")
            lines.append(f"  (PT1, through Omega = 6, 8, 10: rho = {o['rho']:.3f}, power tail {opt}; candidate "
                         f"{o['candidate_value']:.12f}, u {o['candidate_u']:.2e})")
            parts = ", ".join(f"{k} {'none' if v is None else f'{v:.2e}'}" for k, v in y["u_parts"].items())
            cu = "none" if y["candidate_u"] is None else f"{y['candidate_u']:.2e}"
            lines.append(f"  candidate {y['candidate_value']:.12f}, u {cu} ({parts}; 2|D12| {y['twice_step']:.2e})")
        verdict = "no value" if x["value"] is None else f"value {x['value']:.12f}, u {x['u']:.2e}"
        lines.append(f"  => {lab}: variant '{x['variant']}', check (9) {'pass' if x['check9'] else 'FAIL'}: {verdict}"
                     f"; PT1's: {x['pt1_value']['value']:.12f}, u {x['pt1_value']['u']:.2e}")
        lines.append("")
    lines.append("Every number here is an estimate; no printed value is used or compared here.")
    return {"rule": "PT2", "checks": {k: [bool(p), d] for k, (p, d) in checks.items()}, "rows": values,
            "row_seconds": new["seconds"], "row_N": new["N"]}, "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("row")
    sub.add_parser("value")
    args = ap.parse_args(argv)
    if args.cmd == "row":
        print(run_row())
        return
    if VALUE_FILE.exists():
        raise SystemExit(f"{VALUE_FILE} exists: rule PT2 is applied once")
    rows = load_rows()
    pt1_value, pt1_rows = load_inputs()
    data, text = apply_rule(rows, pt1_value, pt1_rows)
    VALUE_FILE.write_text(json.dumps(data, indent=1) + "\n")
    OUTPUT_FILE.write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
