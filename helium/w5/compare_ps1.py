#!/usr/bin/env python3
"""W5 run 6: compare rule PS1's Q_B and Q_C spin rows of 2^3P (ps1_value.json) with PYP21 Table 3, and read M3.

Run only after ps1_value.json was pushed. Exploratory parts are marked.

PYP21 = arXiv:2103.01037v2, hea7lamb_v2.tex, Table 3 (tab:sec:2P1): the rows 3P^o (Q_B), 3D^o (Q_B),
1P^o (Q_C), 1D^o (Q_C), printed values at lines 556, 561, 569, 574; Table 5's E_SE for 2^3P at line 847.
The printed values are read from helium/targets/reference_values.yaml (records named by `location`) with
C0's reader. u(ref) is half a unit of the last printed digit (the project's convention for a printed
number without a stated uncertainty, as in compare_so1.py).

  python helium/w5/compare_ps1.py [--sources DIR] > helium/w5/compare_ps1_output.txt
"""

import argparse
import copy
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c0"))
import c0_reassemble as c0  # noqa: E402

ROWS = [  # (our key, fragment of the Table 3 record's quantity, source line of the printed value, its fragment)
    ("3Po", r"i\epsilon^{ijk}Q^{\prime j}_B\big|n^3\!P^k", 556, r"-0.008\,025"),
    ("3Do", r"Q^{\prime j}_B\big|n^3\!D^{ij}", 561, r"-0.000\,555"),
    ("1Po", r"Q^{\prime j}_C\big|n^1\!P^k", 569, r"-0.028\,515"),
    ("1Do", r"Q^{\prime j}_C\big|n^1\!D^{ij}", 574, r"-0.000\,106"),
]
T5_LINE, T5_FRAGMENT = 847, r"-359.x257"


def check_sources(src):
    text = (Path(src) / "pyp21" / "hea7lamb_v2.tex").read_text().splitlines()
    bad = [(key, line) for key, _, line, frag in ROWS if frag not in text[line - 1]]
    if T5_FRAGMENT not in text[T5_LINE - 1] or r"E^{(7)}_{\rm SE}" not in text[T5_LINE - 1]:
        bad.append(("Table 5 E_SE", T5_LINE))
    return bad


def verdict(diff, U):
    if abs(diff) <= U:
        return "agree"
    if abs(diff) > 3 * U:
        return "more than 3U apart (\"disagree\" needs W5c and the expert)"
    return "in between"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    args = ap.parse_args()
    value = json.loads((HERE / "ps1_value.json").read_text())
    ours = value["rows"]
    records = c0.load_records()
    table3 = [r for r in c0.pyp21(records, 3) if r["state"] == "2^3P"]
    print("W5 run 6: rule PS1's Q_B and Q_C spin rows of 2^3P against PYP21 Table 3 (alpha^7 m); M3 read with them")
    print("Ours: helium/w5/ps1_value.json (pushed before this script was run). Estimates (plain sums).")
    if args.sources:
        bad = check_sources(args.sources)
        print(f"Source lines checked: {'all fragments found' if not bad else bad}")
    print("")
    print("1. Each row as its label states, against the printed row (section 2 rule; u(ref) = half the last digit)")
    print(f"   {'row':<5} {'ours':>13} {'u':>9} {'printed':>10} {'u(ref)':>8} {'ours - printed':>15} {'U':>9}  "
          f"ours/printed  verdict")
    found = {}
    for key, frag, line, _ in ROWS:
        rec = [r for r in table3 if frag in r["quantity"]]
        assert len(rec) == 1, key
        printed = rec[0]["value"]
        p = float(printed)
        uref = float(c0.half_ulp(printed))
        o, u = ours[key]["value"], ours[key]["u"]
        if not ours[key]["has_value"]:
            print(f"   {key:<5} rule PS1 gives no value (its row at the largest basis: {o:.9f})")
            continue
        found[key] = (o, u, p, uref, printed)
        d = o - p
        print(f"   {key:<5} {o:>13.9f} {u:>9.1e} {printed:>10} {uref:>8.1e} {d:>+15.9f} {u + uref:>9.1e}  "
              f"{o / p:>12.4f}  {verdict(d, u + uref)}")
    print("")
    print("2. M3: the two readings of the printed rows, tested on each row and on their sum (section 2 rule)")
    print("   (a) every row is printed as its label states: ours = printed;")
    print("   (b) the rows are printed at half their labelled sums: ours = 2 x printed (u(ref) doubles).")
    for key, (o, u, p, uref, _) in found.items():
        da, db = o - p, o - 2 * p
        print(f"   {key:<5} (a): ours - printed = {da:+.9f}, U = {u + uref:.1e}: {verdict(da, u + uref)}")
        print(f"   {'':<5} (b): ours - 2 x printed = {db:+.9f}, U = {u + 2 * uref:.1e}: {verdict(db, u + 2 * uref)}")
    if len(found) == len(ROWS) and value["sum"]["has_value"]:
        so, su = value["sum"]["value"], value["sum"]["u"]
        sp_ = sum(v[2] for v in found.values())
        su_ref = sum(v[3] for v in found.values())
        print(f"   sum   ours {so:.9f} (u {su:.1e}); printed sum {sp_:.6f} (u(ref) {su_ref:.1e}); ours/printed {so / sp_:.4f}")
        print(f"         (a): ours - printed = {so - sp_:+.9f}, U = {su + su_ref:.1e}: {verdict(so - sp_, su + su_ref)}")
        print(f"         (b): ours - 2 x printed = {so - 2 * sp_:+.9f}, U = {su + 2 * su_ref:.1e}: "
              f"{verdict(so - 2 * sp_, su + 2 * su_ref)}")
        print("")
        print("3. Exploratory: E_SE(2^3P) by C0's code on the printed formula and Tables 2-4, with the four printed Q_B")
        print("   and Q_C rows replaced by ours, entered as the derived formula says (each once; the printed Q_D rows")
        print("   twice, Q'_D = 2 Q_D; NOTES 10c, 10f). Every other input is printed, including S_HR.")
        inp, t5, _ = c0.load_inputs(records)
        printed_t5 = t5[(c0.T5_ROWS["E_SE"], "2^3P")]["value"]
        inp2 = copy.deepcopy(inp)
        inp2["2^3P"]["spin_rows"] = [f"{found[k][0]:.12f}" for k, *_ in ROWS] + list(inp["2^3P"]["spin_rows_D"])
        e_ours = c0.evaluate_state(inp2, "2^3P", variant="D_rows_twice", spin_factor=1)["E_SE"]
        e_derived = c0.evaluate_state(inp, "2^3P", variant="D_rows_twice", spin_factor=1)["E_SE"]
        e_twice = c0.evaluate_state(inp, "2^3P", spin_factor=2)["E_SE"]
        mid, rad = float(e_ours.mid()), float(e_ours.rad())
        uref5 = float(c0.half_ulp(printed_t5))
        d = mid - float(printed_t5)
        U = su + rad + uref5
        print(f"   with our rows:                              {mid:.6f} (u {su:.1e} from our rows, + {rad:.1e} from the"
              " printed inputs' rounding)")
        print(f"   with the printed rows, as derived:          {float(e_derived.mid()):.6f}")
        print(f"   with the printed rows all counted twice:    {float(e_twice.mid()):.6f}")
        print(f"   Table 5:                                    {printed_t5}")
        print(f"   ours - Table 5 = {d:+.6f}, U = {U:.1e}: {verdict(d, U)} (exploratory: every other input is printed)")
    print("")
    print("Reading. See helium/w5/NOTES.md section 15 (written after this output). Not blind; not checked by W5c.")


if __name__ == "__main__":
    main()
