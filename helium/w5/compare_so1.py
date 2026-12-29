#!/usr/bin/env python3
"""W5 run 2: compare rule SO1's spin rows of 2^3S (so1_value.json) with PYP21 Table 2, and read M3.

Run only after so1_value.json was pushed. Exploratory parts are marked.

PYP21 = arXiv:2103.01037v2, hea7lamb_v2.tex, Table 2 (tab:sec:2S1): the rows 3P^e, 1P^e, 3D^e
(values at lines 509, 514, 519), and Table 5's E_SE for 2^3S (line 847). The printed values are
read from helium/targets/reference_values.yaml (records named by `location`) with C0's reader.
u(ref) is half a unit of the last printed digit (the project's convention for a printed number
without a stated uncertainty; R3 run 1, still to be confirmed by the owner).

  python helium/w5/compare_so1.py [--sources DIR] > helium/w5/compare_so1_output.txt
"""

import argparse
import copy
import json
import sys
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c0"))
import c0_reassemble as c0  # noqa: E402

ROWS = [  # (our key, fragment of the Table 2 record's quantity, source line of the printed value, its fragment)
    ("3Pe row", r"Q^{\prime i}_B", 509, r"-0.003\,868"),
    ("1Pe row", r"Q^{\prime i}_C", 514, r"-0.000\,195"),
    ("3De row", r"Q^{ij}_D", 519, r"-0.001\,225"),
]
T5_LINE, T5_FRAGMENT = 847, r"-379.x061"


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
        return "disagree (needs W5c and the expert before it is called that)"
    return "in between"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    args = ap.parse_args()
    ours = json.loads((HERE / "so1_value.json").read_text())["results"]
    records = c0.load_records()
    table2 = [r for r in c0.pyp21(records, 2) if r["state"] == "2^3S"]
    print("W5 run 2: rule SO1's spin rows of 2^3S against PYP21 Table 2 (alpha^7 m); M3 read with them")
    print("Ours: helium/w5/so1_value.json (pushed before this script was run). Estimates.")
    if args.sources:
        bad = check_sources(args.sources)
        print(f"Source lines checked: {'all fragments found' if not bad else bad}")
    print("")
    print("1. Each row as its label states, against the printed row (section 2 rule; u(ref) = half the last digit)")
    print(f"   {'row':<8} {'ours':>14} {'u':>9} {'printed':>10} {'u(ref)':>8} {'ours - printed':>15} {'U':>9}  verdict"
          f"{'':<10} ours/printed")
    found = {}
    for key, frag, line, _ in ROWS:
        rec = [r for r in table2 if frag in r["quantity"]]
        assert len(rec) == 1, key
        printed = rec[0]["value"]
        p = float(printed)
        uref = float(c0.half_ulp(printed))
        o, u = ours[key]["value"], ours[key]["u"]
        if o is None:
            print(f"   {key:<8} rule SO1 gives no value")
            continue
        found[key] = (o, u, p, uref)
        d = o - p
        print(f"   {key:<8} {o:>14.9f} {u:>9.1e} {printed:>10} {uref:>8.1e} {d:>+15.9f} {u + uref:>9.1e}  "
              f"{verdict(d, u + uref):<17} {o / p:.4f}")
    print("")
    print("2. M3: the two readings of the printed rows, tested on each row (section 2 rule)")
    print("   (a) every row is printed as its label states: ours = printed;")
    print("   (b) the Q_B and Q_C rows are printed at half their labelled sums (the 3D^e row as labelled):")
    print("       ours = 2 x printed for 3P^e and 1P^e, ours = printed for 3D^e. Under (b), u(ref) doubles.")
    for key, (o, u, p, uref) in found.items():
        da = o - p
        fb = 2 if key in ("3Pe row", "1Pe row") else 1
        db = o - fb * p
        print(f"   {key:<8} (a): ours - printed = {da:+.9f}, U = {u + uref:.1e}: {verdict(da, u + uref)}")
        print(f"   {'':<8} (b): ours - {fb} x printed = {db:+.9f}, U = {u + fb * uref:.1e}: {verdict(db, u + fb * uref)}")
    print("")
    if all(k in found for k in ("3Pe row", "1Pe row", "3De row")):
        print("3. Exploratory: E_SE(2^3S) by C0's code on the printed formula and Tables 2-4, with the three printed spin")
        print("   rows replaced by ours and entered as the derived formula says (3P^e + 1P^e + 2 x 3D^e; NOTES 10c, 10f):")
        inp, t5, _ = c0.load_inputs(records)
        printed_t5 = t5[(c0.T5_ROWS["E_SE"], "2^3S")]["value"]
        inp2 = copy.deepcopy(inp)
        vals = [f"{found[k][0]:.12f}" for k in ("3Pe row", "1Pe row", "3De row")]
        inp2["2^3S"]["spin_rows"] = vals
        inp2["2^3S"]["spin_rows_D"] = [vals[2]]
        e_ours = c0.evaluate_state(inp2, "2^3S", variant="D_rows_twice", spin_factor=1)["E_SE"]
        e_printed_rows = c0.evaluate_state(inp, "2^3S", variant="D_rows_twice", spin_factor=1)["E_SE"]
        e_twice = c0.evaluate_state(inp, "2^3S", spin_factor=2)["E_SE"]
        u_spin = sum(found[k][1] for k in ("3Pe row", "1Pe row")) + 2 * found["3De row"][1]
        mid = float(e_ours.mid())
        rad = float(e_ours.rad())
        uref5 = float(c0.half_ulp(printed_t5))
        d = mid - float(printed_t5)
        U = u_spin + rad + uref5
        print(f"   with our rows:                          {mid:.6f} (u {u_spin:.1e} from our rows, + {rad:.1e} from the printed"
              " inputs' rounding)")
        print(f"   with the printed rows, as derived:      {float(e_printed_rows.mid()):.6f}")
        print(f"   with the printed rows all counted twice: {float(e_twice.mid()):.6f}")
        print(f"   Table 5:                                {printed_t5}")
        print(f"   ours - Table 5 = {d:+.6f}, U = {U:.1e}: {verdict(d, U)} (exploratory: every other input is printed)")
        print("")
        sum_bc = found["3Pe row"][0] + found["1Pe row"][0]
        print(f"   The Q_B and Q_C rows of ours add up to {sum_bc:+.6f} alpha^7 m; the printed ones to "
              f"{float(Decimal(inp['2^3S']['spin_rows'][0]) + Decimal(inp['2^3S']['spin_rows'][1])):+.6f}.")
    print("")
    print("Reading. See helium/w5/NOTES.md section 11 (written after this output). Not blind; not checked by W5c.")


if __name__ == "__main__":
    main()
