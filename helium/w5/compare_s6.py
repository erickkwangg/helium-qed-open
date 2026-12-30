#!/usr/bin/env python3
"""W5 task step 5, part 2: compare rule S6's E_SE (s6_values.json) with PYP21 Table 5, where E_2 does not enter.

Run only after s6_values.json was pushed (commit f98a3b2, before this script existed).

PYP21 = arXiv:2103.01037v2, hea7lamb_v2.tex, Table 5 (tab:ma7), row E_SE (line 847), read from
helium/targets/reference_values.yaml (task S3's transcription, claim T-002) with C0's reader.

Compared: He+(1S) only. E_2 is an electron-electron term, so it does not enter He+.
Not compared: 2^3S and 2^3P. Our helium values are A + B h2, and a comparison needs a value of h2 (E_2's
coefficient). Rule S6 left that choice to the owner's decision on E_2 (NOTES 21g): the paper's printed h2 would test
everything except E_2, and ours would also compare E_2 with the paper. So this script prints no helium comparison.

The rule (rule S6's docstring, as rule S5's): U = u_num(ours) + half a unit of the printed last digit; agree if
|diff| <= U; disagree if |diff| > 3U (unconfirmed until the checker W5c and the expert); in between otherwise.
He+ is exact on our side (u_num = 0).

A further row, a check of where any difference comes from, not a comparison with the paper's numbers: ours minus
PYP21's printed He+ formula (C0's checked transcription, helium/checks/c0/formulas.py, HEP_SE of lines 679-682) at
ln(Lambda) = ln(alpha^2) (PYP21 line 689, as C0 evaluates it). Our He+ value is F_H by the matching (stage D7 part 5,
which took F_H from task C8's separate transcription of the same lines), so this must be 0.

  python helium/w5/compare_s6.py [--sources DIR] > helium/w5/compare_s6_output.txt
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
T5_ROW = "$E^{(7)}_{\\rm SE}$"
FRAGMENTS = [
    ("Table 5 E_SE", 847, r"$E^{(7)}_{\rm SE}$ & -379.x061 & -359.x257 & -367.x554\\"),
    ("He+ E_SE formula", 679, r"E^{(7)}_{\rm SE}({\rm He}^+,1S)"),
    ("He+: Lambda -> alpha^2", 689, r"as $\Lambda\rightarrow\alpha^2$."),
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


def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="directory with pyp21/hea7lamb_v2.tex")
    a = ap.parse_args(argv)
    ours = json.loads((HERE / "s6_values.json").read_text())
    const = ours["constants"]
    unit_kHz = mp.mpf(const["unit_MHz"]) * 1000
    _, t5, _ = c0.load_inputs(c0.load_records())
    print("W5 task step 5, part 2: rule S6's E_SE against PYP21 Table 5 (arXiv:2103.01037v2), He+ only")
    print("Ours: helium/w5/s6_values.json (pushed in f98a3b2 before this script existed); all its guards pass: "
          f"{ours['all_guards_pass']}.")
    bad = None
    if a.sources:
        bad = check_sources(a.sources)
        print("Source lines checked: " + ("all fragments found" if not bad else f"NOT FOUND: {bad}"))
    else:
        print("Source lines not checked (no --sources).")
    print("Units alpha^7 m; 1 alpha^7 m = " + mp.nstr(unit_kHz, 8) + " kHz. U = u_num + half a unit of the printed "
          "last digit.")
    print("")
    st = "He+(1S)"
    o = ours["values"][st]
    v = mp.mpf(o["value"])
    rec = t5[(T5_ROW, st)]
    p = rec["value"]
    ulp = mp.mpf(10) ** (-len(p.split(".")[1]))
    diff = v - mp.mpf(p)
    U = float(o["u_num"]) + float(ulp) / 2
    ver = verdict(float(diff), U)
    print(f"{'term':5} {'state':8} {'ours':>18} {'u_num':>6} {'Table 5':>9} {'ours-T5':>10} {'U':>8} {'|d|/U':>6}  verdict")
    print(f"{'E_SE':5} {st:8} {mp.nstr(v, 12):>18} {o['u_num']:>6} {p:>9} {mp.nstr(diff, 4):>10} {U:8.1e} "
          f"{abs(float(diff)) / U:6.2f}  {ver}")
    # ours minus the printed He+ formula (C0's transcription) at ln(Lambda) = ln(alpha^2)
    alpha = 1 / sp.Float(const["inv_alpha"], 40)
    env = {fm.Z: 2, fm.lnLam: sp.log(alpha**2), fm.lnZa: sp.log(2 * alpha)}
    pf = mp.mpf(sp.N(fm.HEP_SE.subs(env), 35))
    d_pf = v - pf
    ok_pf = abs(d_pf) < mp.mpf("1e-12")
    print("")
    print(f"Ours - PYP21's printed He+ formula (C0's transcription, lines 679-682) at ln(Lambda) = ln(alpha^2): "
          f"{mp.nstr(d_pf, 3)} ({'zero to the 15 digits stored in s6_values.json, as the matching requires' if ok_pf else 'NOT 0'})")
    print("")
    print("Not compared: E_SE of 2^3S and 2^3P. Ours is A + B h2 (s6_values.json); a comparison needs a value of h2,")
    print("which waits for the owner's decision on E_2 (NOTES 21g).")
    out = {"He+(1S)": {"ours": o["value"], "u_num": o["u_num"], "table5": p, "location": rec["location"],
                       "diff": mp.nstr(diff, 6), "diff_kHz": mp.nstr(diff * unit_kHz, 4), "U": f"{U:.2e}",
                       "verdict": ver, "ours_minus_printed_formula": mp.nstr(d_pf, 6),
                       "ours_minus_printed_formula_is_zero": bool(ok_pf)},
           "not_compared": {"2^3S": "needs h2 (owner's decision on E_2, NOTES 21g)",
                            "2^3P": "needs h2 (owner's decision on E_2, NOTES 21g)"},
           "source_check": None if bad is None else {"missing": bad, "n_fragments": len(FRAGMENTS)}}
    (HERE / "compare_s6.json").write_text(json.dumps(out, indent=1) + "\n")
    return 0 if ok_pf and not bad else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
