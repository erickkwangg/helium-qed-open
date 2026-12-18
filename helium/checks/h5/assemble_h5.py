#!/usr/bin/env python3
"""Task H5: all of PYP21 Table 4 against our values, and E_SE, E_VP, E_rad2, E_rad3 (and E_exch)
re-assembled from our values (exploratory, DEVIATIONS.md D-003).

    python helium/checks/h5/assemble_h5.py > helium/checks/h5/assemble_h5_output.txt

Inputs: our values from helium/checks/h3/results_23*.json (H3's operators) and
helium/checks/h5/results_h5_23*.json (the rest). The formulas are C0's checked transcription
(helium/checks/c0/formulas.py, PYP21 lines 245-258, 272-275, 297-334, 389-403, 412, 418-427), evaluated
by C0's own evaluate_state with: our Q values in place of Table 4's; the spin-dependent rows of
Tables 2-3 counted twice (M3, the reading with which C0 and C0c reproduce Table 5; M1 and M2 concern
only the He⁺ column); the second-order sums S_HR, S_EX and the spin rows taken from PYP21 Tables 2-3
(not recomputed); E⁽⁴⁾ from PYP16 Table II and E0 from Aznabaev et al. 2018 (as C0; our E0 agrees to
13 digits). Values are midpoints (rounded=False). Uncertainties of our values are estimates:
basis tail (assemble_h3.basis_uncertainty) plus the change between two quadrature orders.

Run 2 (2026-12-18): Q56, Q57 and Q57_kato_cusp come from q57_log.py (integration by parts, rows up
to Ω = 12, its rule in its docstring) in place of run 1's rows; Q40 and Q41 of 2³S come from task R3
run 16 (helium/w2/e6_recoil_vi_23S.json, its own rule). Run 3: Q40 and Q41 of 2³P come from
q40_q41_p.py (q40_q41_23P.json, its rule in its docstring), when that rule gives a value. Each
row gets the verdict of PREREGISTRATION.md section 2 as compare_w2.py applies it: U = u(ours) +
half a unit of the printed last digit; agree if |diff| <= U, disagree if > 3U (unconfirmed: the
rule needs the checker and the expert), otherwise in between. The terms are compared the same way
with u(term) = the sum of |dE/dQ| u(Q) over our Q values (the inputs taken from the paper carry no u).
"""

import json
import pathlib
import sys

from flint import arb

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c0"))
sys.path.insert(0, str(ROOT / "helium" / "checks" / "h3"))
import c0_reassemble as c0  # noqa: E402
from assemble_h3 import basis_uncertainty  # noqa: E402

STATES = ("2^3S", "2^3P")
TAG = {"2^3S": "23S", "2^3P": "23P"}
H3_EXACT = ("Q1", "Q3", "Q52", "Q6T", "Q7", "Q53")
H3_QUAD = ("Q9", "Q10", "Q18", "Q25", "Q54", "Q55", "Q58", "Q59", "Q60", "Q61", "Q62", "Q63")
TERMS = ("E_SE", "E_VP", "E_rad2", "E_rad3", "E_exch")
T5_ROW = {"E_SE": "$E^{(7)}_{\\rm SE}$", "E_VP": "$E^{(7)}_{\\rm VP}$", "E_rad2": "$E^{(7)}_{\\rm rad2}$",
          "E_rad3": "$E^{(7)}_{\\rm rad3}$", "E_exch": "$E^{(7)}_{\\rm exch}$"}


def our_values(state):
    """{op: (value, u, [(omega, value), ...])} from H3 and H5 results."""
    out = {}
    h3 = json.loads((ROOT / "helium" / "checks" / "h3" / f"results_{TAG[state]}.json").read_text())
    for op in H3_EXACT + H3_QUAD:
        src = "exact" if op in H3_EXACT else "quadrature"
        series = [(r["omega"], float(r[src][op])) for r in h3["runs"]]
        u = basis_uncertainty([v for _, v in series])
        qc = h3.get("quadrature_check", {}).get("values", {})
        if src == "quadrature" and op in qc:
            u += abs(series[-1][1] - float(qc[op]))
        out[op] = (series[-1][1], u, series)
    h5 = json.loads((HERE / f"results_h5_{TAG[state]}.json").read_text())
    qc = h5.get("quadrature_check", {}).get("values", {})
    for op in h5["runs"][-1]["values"]:
        series = [(r["omega"], float(r["values"][op])) for r in h5["runs"]]
        u = basis_uncertainty([v for _, v in series])
        if op in qc:
            u += abs(series[-1][1] - float(qc[op]))
        out[op] = (series[-1][1], u, series)
    q57 = HERE / f"q57_log_{TAG[state]}.json"
    d = json.loads(q57.read_text()) if q57.exists() else {"runs": []}
    if len(d["runs"]) >= 3:
        qc = d.get("quadrature_check", {})
        for op in ("Q56", "Q57", "Q57_kato_cusp"):
            series = [(r["omega"], float(r["values"][op])) for r in d["runs"]]
            u = basis_uncertainty([v for _, v in series])
            if qc.get("omega") == series[-1][0]:
                u += abs(series[-1][1] - float(qc["values"][op]))
            out[op] = (series[-1][1], u, series)
    if state == "2^3S":
        r3 = json.loads((ROOT / "helium" / "w2" / "e6_recoil_vi_23S.json").read_text())
        for op in ("Q40", "Q41"):
            series = sorted((int(o), float(r[op])) for o, r in r3["rows"].items())
            out[op] = (float(r3["values"][op]), float(r3["u"][op]), series)
    else:
        p = HERE / "q40_q41_23P.json"
        rule = json.loads(p.read_text()).get("rule", {}) if p.exists() else {}
        for op in ("Q40", "Q41"):
            if op in rule.get("values", {}):
                rows = json.loads(p.read_text())["rows"]
                kind = "laplacian" if op == "Q40" else "cartesian"
                series = [(int(o), float(r[kind]["10"][op])) for o, r in rows.items()]
                out[op] = (float(rule["values"][op]), float(rule["u"][op]), series)
    # Q2 = 4πδ³(r) and Q5 = 4πδ³(r)/r1 vanish identically for spatially antisymmetric states
    out["Q2"] = (0.0, 0.0, [])
    out["Q5"] = (0.0, 0.0, [])
    return out


def section2_verdict(diff, u, half_ulp):
    """PREREGISTRATION.md section 2 as compare_w2.py applies it: U = u(ours) + u(reference)."""
    U = u + half_ulp
    if abs(diff) <= U:
        return "agree"
    if abs(diff) > 3 * U:
        return "disagree (unconfirmed)"
    return "in between"


def main():
    records = c0.load_records()
    inp, t5, _ = c0.load_inputs(records)
    summary = {}
    print("Task H5: PYP21 Table 4 against our values; E_SE, E_VP, E_rad2, E_rad3, E_exch re-assembled (exploratory, D-003)")
    print("Our values are estimates; u = basis-tail estimate + quadrature-order change (an estimate).")
    for st in STATES:
        ours = our_values(st)
        print(f"\n== {st}")
        print(f"{'op':6} {'ours':>16} {'u (est.)':>9} {'Table 4':>12} {'ours−T4':>11} {'|diff|/u':>8}  rounds")
        rows = {}
        names = sorted((k for k in inp[st] if k.startswith("Q")), key=lambda k: (int(k[1:].rstrip("T")), k))
        for op in names:
            printed = inp[st][op]
            if op not in ours:
                print(f"{op:6} {'not computed':>16} {'':9} {printed:>12}")
                rows[op] = {"table4": printed, "ours": None}
                continue
            v, u, _ = ours[op]
            diff = v - float(printed)
            half_ulp = 0.5 * 10 ** (-len(printed.split(".")[1])) if "." in printed else 0.5
            rounds = abs(diff) <= half_ulp + 1e-15
            ratio = abs(diff) / u if u > 0 else float("inf")
            verdict = section2_verdict(diff, u, half_ulp)
            rows[op] = {"ours": v, "u": u, "table4": printed, "diff": diff, "rounds_to_table": rounds,
                        "U": u + half_ulp, "verdict": verdict}
            print(f"{op:6} {v:16.10f} {u:9.1e} {printed:>12} {diff:11.2e} {ratio:8.1f}  {'yes' if rounds else 'NO ':3}  {verdict}")
        # re-assembly: our values replace Table 4's (where computed)
        mine = {k: dict(v) if isinstance(v, dict) else (list(v) if isinstance(v, list) else v) for k, v in inp.items()}
        for op, (v, _, _) in ours.items():
            if op in mine[st]:
                mine[st][op] = repr(v)
        e_t4 = c0.evaluate_state(inp, st, rounded=False, spin_factor=2)
        e_us = c0.evaluate_state(mine, st, rounded=False, spin_factor=2)
        # with Q57 from the exact cusp
        mine_k = {k: (dict(v) if isinstance(v, dict) else v) for k, v in mine.items()}
        mine_k[st]["Q57"] = repr(ours["Q57_kato_cusp"][0])
        e_k = c0.evaluate_state(mine_k, st, rounded=False, spin_factor=2)
        # sensitivity: dE/dQ by finite difference of the linear formulas (exact for linear dependence)
        print(f"\n{'term':7} {'ours':>14} {'from Table 4':>14} {'Table 5':>10} {'ours−T5':>10} {'ours−T4asm':>11}  (α⁷m; spin rows ×2)")
        terms = {}
        for term in TERMS:
            o, t = float(e_us[term].mid()), float(e_t4[term].mid())
            p = t5[(T5_ROW[term], st)]["value"]
            terms[term] = {"ours": o, "table4_assembled": t, "table5": p, "ours_Q57_kato": float(e_k[term].mid())}
            print(f"{term:7} {o:14.6f} {t:14.6f} {p:>10} {o - float(p):+10.6f} {o - t:+11.6f}")
        print(f"(E_SE with Q57 from the exact cusp f′(0) = −2Z f(0): {terms['E_SE']['ours_Q57_kato']:.6f})")
        # error budget and largest contributions to ours − Table 4 assembled
        env = e_us["_env"]
        contrib = []
        for op, (v, u, _) in ours.items():
            if op not in inp[st] or op not in env:
                continue
            pert = {k: (dict(vv) if isinstance(vv, dict) else vv) for k, vv in mine.items()}
            pert[st][op] = repr(v + 1e-6)
            e_p = c0.evaluate_state(pert, st, rounded=False, spin_factor=2)
            tot_d, tot_u = 0.0, 0.0
            for term in TERMS:
                d = (float(e_p[term].mid()) - terms[term]["ours"]) / 1e-6
                terms[term]["u"] = terms[term].get("u", 0.0) + abs(d) * u
            for term in TERMS:  # the formulas are linear in each Q, so this difference quotient is exact
                d = (float(e_p[term].mid()) - terms[term]["ours"]) / 1e-6
                tot_d += d * (v - float(inp[st][op]))
                tot_u += abs(d) * u
            contrib.append((abs(tot_d), op, tot_d, tot_u))
        contrib.sort(reverse=True)
        print("Largest effects of (ours − Table 4) on E_SE + E_VP + E_rad2 + E_rad3 + E_exch, and the estimated u_E:")
        for _, op, d, uu in contrib[:10]:
            print(f"   {op:6} ΔE = {d:+.2e}  u_E = {uu:.1e}")
        for term in TERMS:
            p = terms[term]["table5"]
            half = 0.5 * 10 ** (-len(p.split(".")[1]))
            diff = terms[term]["ours"] - float(p)
            terms[term]["verdict_table5"] = section2_verdict(diff, terms[term]["u"], half)
            gap = terms[term]["table4_assembled"] - float(p)
            print(f"   {term:7} ours − Table 5 = {diff:+.6f}, u(ours) = {terms[term]['u']:.1e}, "
                  f"U = {terms[term]['u'] + half:.1e}: {terms[term]['verdict_table5']}"
                  f"  (Table 4 assembly − Table 5 = {gap:+.6f}; C0's M4)")
        counts = {}
        for r in rows.values():
            if r.get("verdict"):
                counts[r["verdict"]] = counts.get(r["verdict"], 0) + 1
        print("Table 4 verdicts:", ", ".join(f"{k}: {v}" for k, v in sorted(counts.items())),
              "; not computed:", ", ".join(k for k, r in rows.items() if r.get("ours") is None) or "none")
        budget = sum(c[3] for c in contrib)
        print(f"Estimated uncertainty of the sum from our values: {budget:.1e} α⁷m")
        summary[st] = {"operators": rows, "terms": terms, "budget": budget,
                       "contributions": {op: {"delta_E": d, "u_E": uu} for _, op, d, uu in contrib}}
    (HERE / "assemble_h5.json").write_text(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
