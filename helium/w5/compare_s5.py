#!/usr/bin/env python3
"""W5 task step 5, part 1: compare rule S5's values (s5_values.json) with PYP21 Table 5.

Run only after s5_values.json was pushed (commit 0a92b13, before this script existed).

PYP21 = arXiv:2103.01037v2, hea7lamb_v2.tex, Table 5 (tab:ma7), rows E_VP, E_rad2, E_rad3 (lines 848-850),
read from helium/targets/reference_values.yaml (task S3's transcription, claim T-002) with C0's reader.

The rule (rule S5's docstring): U = u_num(ours) + half a unit of the printed last digit; agree if |diff| <= U;
disagree if |diff| > 3U (unconfirmed: PREREGISTRATION.md section 2 needs the checker W5c and the expert);
in between otherwise. For the entries that C0 found truncated rather than rounded (C0's M4:
helium/checks/c0/REPORT.md), the truncation reading is given too: the true value then lies between the
printed one and one unit further from zero, so its centre is half a unit further out, with half a unit as u.

Two further rows, not comparisons with the paper's numbers but a check of where any difference comes from:
ours minus PYP21's printed formula (C0's checked transcription, helium/checks/c0/formulas.py) evaluated at the
same inputs as ours. By stage D9 part 3 this must be exactly (13/126 - 13/63) Q6T/pi for E_VP (VP3) and 0
for E_rad2, E_rad3 and He+'s E_VP (C0's reading A, with the 1/pi of C0's M2).

  python helium/w5/compare_s5.py [--sources DIR] > helium/w5/compare_s5_output.txt
"""

import argparse
import json
import pathlib
import sys

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c0"))
import c0_reassemble as c0  # noqa: E402
import formulas as fm  # noqa: E402

mp.mp.dps = 40
TERMS = ("E_VP", "E_rad2", "E_rad3")
STATES = ("2^3S", "2^3P", "He+(1S)")
T5_ROW = {"E_VP": "$E^{(7)}_{\\rm VP}$", "E_rad2": "$E^{(7)}_{\\rm rad2}$", "E_rad3": "$E^{(7)}_{\\rm rad3}$"}
M4 = {("E_VP", "2^3S"), ("E_rad2", "2^3S"), ("E_rad2", "He+(1S)")}  # C0 REPORT.md, M4 rows of these terms
FRAGMENTS = [
    ("Table 5 E_VP", 848, r"$E^{(7)}_{\rm VP}$ & -36.x094 & -34.x381 & -34.x716\\"),
    ("Table 5 E_rad2", 849, r"$E^{(7)}_{\rm rad2}$ & -72.x471 & -69.x096 & -69.x885\\"),
    ("Table 5 E_rad3", 850, r"$E^{(7)}_{\rm rad3}$ & 0.x223 & 0.x213 & 0.x215\\"),
]


def check_sources(src):
    text = (pathlib.Path(src) / "pyp21" / "hea7lamb_v2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [(name, line) for name, line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


def verdict(diff, U):
    if abs(diff) <= U:
        return "agree"
    if abs(diff) > 3 * U:
        return "disagree (unconfirmed)"
    return "in between"


def printed_formula(term, state, budget, const):
    """PYP21's printed formula (C0's transcription) at our inputs."""
    env = {fm.Z: 2, sp.Symbol("La"): sp.log(sp.Float(const["inv_alpha"], 40) ** 2),
           sp.Symbol("B50"): sp.Float(const["B50"], 40), sp.Symbol("a4"): sp.polylog(4, sp.Rational(1, 2)),
           sp.Symbol("lnZa"): sp.log(2 / sp.Float(const["inv_alpha"], 40))}
    if state == "He+(1S)":
        expr = {"E_VP": fm.HEP_VP, "E_rad2": fm.RAD2.subs(sp.Symbol("Q1"), fm.Q1_HEPLUS),
                "E_rad3": fm.RAD3.subs(sp.Symbol("Q1"), fm.Q1_HEPLUS)}[term]
    else:
        expr = {"E_VP": fm.VP_FIRST + fm.VP_SEC, "E_rad2": fm.RAD2, "E_rad3": fm.RAD3}[term]
        env.update({sp.Symbol(k): sp.Float(b["value"], 30) for k, b in budget.items()})
    e = expr.subs(env)
    left = [s.name for s in e.free_symbols]
    if left:
        raise KeyError(f"{term} {state}: no input for {left}")
    return mp.mpf(sp.N(e, 35))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="directory with pyp21/hea7lamb_v2.tex")
    args = ap.parse_args()
    ours = json.loads((HERE / "s5_values.json").read_text())
    const = ours["constants"]
    unit_kHz = mp.mpf(const["unit_MHz"]) * 1000
    _, t5, _ = c0.load_inputs(c0.load_records())
    print("W5 task step 5, part 1: rule S5's E_VP, E_rad2, E_rad3 against PYP21 Table 5 (arXiv:2103.01037v2)")
    print("Ours: helium/w5/s5_values.json (pushed in 0a92b13 before this script existed); all its guards pass: "
          f"{ours['all_guards_pass']}.")
    if args.sources:
        bad = check_sources(args.sources)
        print("Source lines checked: " + ("all fragments found" if not bad else f"NOT FOUND: {bad}"))
    else:
        print("Source lines not checked (no --sources).")
    print("Units alpha^7 m; 1 alpha^7 m = " + mp.nstr(unit_kHz, 8) + " kHz. U = u_num + half a unit of the printed "
          "last digit. u_B50 is shared with PYP21 (same B50) and not in U.")
    print("")
    hdr = f"{'term':7} {'state':8} {'ours':>16} {'u_num':>8} {'Table 5':>9} {'ours-T5':>10} {'U':>8} {'|d|/U':>6}  verdict"
    print(hdr)
    out = {}
    for term in TERMS:
        for st in STATES:
            o = ours["values"][st][term]
            v, u = mp.mpf(o["value"]), float(o["u_num"])
            rec = t5[(T5_ROW[term], st)]
            p = rec["value"]
            ulp = mp.mpf(10) ** (-len(p.split(".")[1]))
            diff = v - mp.mpf(p)
            U = u + float(ulp) / 2
            ver = verdict(float(diff), U)
            row = {"ours": o["value"], "u_num": o["u_num"], "table5": p, "location": rec["location"],
                   "diff": mp.nstr(diff, 6), "diff_kHz": mp.nstr(diff * unit_kHz, 4), "U": f"{U:.2e}",
                   "verdict": ver}
            line = (f"{term:7} {st:8} {mp.nstr(v, 10):>16} {o['u_num']:>8} {p:>9} {mp.nstr(diff, 4):>10} "
                    f"{U:8.1e} {abs(float(diff)) / U:6.2f}  {ver}")
            if (term, st) in M4:
                sign = 1 if mp.mpf(p) > 0 else -1
                centre = mp.mpf(p) + sign * ulp / 2
                dt = v - centre
                vt = verdict(float(dt), U)
                row.update({"truncation_centre": mp.nstr(centre, 8), "diff_truncation": mp.nstr(dt, 6),
                            "verdict_truncation": vt})
                line += f"   [M4, read as truncated: ours - {mp.nstr(centre, 8)} = {mp.nstr(dt, 4)}: {vt}]"
            print(line)
            out[f"{term} {st}"] = row
    print("")
    print("Where the differences come from: ours - PYP21's printed formula at our inputs (C0's transcription)")
    for term in TERMS:
        for st in STATES:
            o = ours["values"][st][term]
            pf = printed_formula(term, st, o.get("budget", {}), const)
            d = mp.mpf(o["value"]) - pf
            if term == "E_VP" and st != "He+(1S)":
                q6t = mp.mpf(o["budget"]["Q6T"]["value"])
                expect = (mp.mpf(13) / 126 - mp.mpf(13) / 63) * q6t / mp.pi
            else:
                expect = mp.mpf(0)
            ok = abs(d - expect) < mp.mpf("1e-12")
            print(f"  {term:7} {st:8} printed formula {mp.nstr(pf, 12):>18}  ours - it = {mp.nstr(d, 6):>12}"
                  f"  expected {mp.nstr(expect, 6):>12} ({'VP3' if expect else 'none'}): {'equal' if ok else 'DIFFERENT'}"
                  f"  ({mp.nstr(d * unit_kHz, 3)} kHz)")
            out[f"{term} {st}"].update({"printed_formula_at_our_inputs": mp.nstr(pf, 15), "ours_minus_formula": mp.nstr(d, 8),
                                        "expected_from_D9": mp.nstr(expect, 8), "explained": bool(ok)})
    counts = {}
    for r in out.values():
        counts[r["verdict"]] = counts.get(r["verdict"], 0) + 1
    print("")
    print("Verdicts (rounded reading): " + ", ".join(f"{k}: {n}" for k, n in sorted(counts.items())))
    (HERE / "compare_s5.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
