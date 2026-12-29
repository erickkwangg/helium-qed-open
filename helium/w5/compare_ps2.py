#!/usr/bin/env python3
"""W5 run 6: compare rule PS2's Q_D spin rows of 2^3P (ps2_value.json) with PYP21 Table 3; then, exploratory,
E_SE(2^3P) with all seven of our spin rows (PS1's and PS2's).

Run only after ps2_value.json was pushed. PYP21 = arXiv:2103.01037v2, hea7lamb_v2.tex, Table 3 (tab:sec:2P1):
the Q_D rows 3P^o, 3D^o, 3F^o, printed values at lines 581, 587, 593. Records read from
helium/targets/reference_values.yaml with C0's reader; u(ref) is half the last printed digit.

  python helium/w5/compare_ps2.py [--sources DIR] > helium/w5/compare_ps2_output.txt
"""

import argparse
import copy
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c0"))
sys.path.insert(0, str(HERE))
import c0_reassemble as c0  # noqa: E402
import compare_ps1 as cp1  # noqa: E402

ROWS = [  # (our key, fragment of the Table 3 record's quantity, source line of the printed value, its fragment)
    ("3Po", r"Q^{ik}_D\big|^3\!P^k", 581, r"-0.002\,429"),
    ("3Do", r"i\epsilon^{ikl} Q^{jk}_D", 587, r"-0.000\,015"),
    ("3Fo", r"n^3\!F^{ijk} \big|Q^{ij}_D", 593, r"-0.000\,495"),
]
verdict = cp1.verdict


def check_sources(src):
    text = (Path(src) / "pyp21" / "hea7lamb_v2.tex").read_text().splitlines()
    return [(key, line) for key, _, line, frag in ROWS if frag not in text[line - 1]]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    args = ap.parse_args()
    ours = json.loads((HERE / "ps2_value.json").read_text())["rows"]
    ps1v = json.loads((HERE / "ps1_value.json").read_text())
    records = c0.load_records()
    table3 = [r for r in c0.pyp21(records, 3) if r["state"] == "2^3P"]
    print("W5 run 6: rule PS2's Q_D spin rows of 2^3P against PYP21 Table 3 (alpha^7 m)")
    print("Ours: helium/w5/ps2_value.json (pushed before this script was run). Estimates (plain sums).")
    if args.sources:
        bad = check_sources(args.sources)
        print(f"Source lines checked: {'all fragments found' if not bad else bad}")
    print("")
    print("1. Each row as its label states, against the printed row (section 2 rule; u(ref) = half the last digit),")
    print("   and against twice the printed row (the reading under which PS1's Q_B and Q_C rows agree):")
    found = {}
    for key, frag, line, _ in ROWS:
        rec = [r for r in table3 if frag in r["quantity"]]
        assert len(rec) == 1, key
        printed = rec[0]["value"]
        p, uref = float(printed), float(c0.half_ulp(printed))
        if not ours[key]["has_value"]:
            print(f"   {key:<5} rule PS2 gives no value (its row at the largest basis: {ours[key]['value']:.9f})")
            continue
        o, u = ours[key]["value"], ours[key]["u"]
        found[key] = (o, u, p, uref)
        print(f"   {key:<5} ours {o:.9f} (u {u:.1e}); printed {printed} (u(ref) {uref:.1e}); ours/printed {o / p:.4f}")
        print(f"         ours - printed = {o - p:+.9f}, U = {u + uref:.1e}: {verdict(o - p, u + uref)}")
        print(f"         ours - 2 x printed = {o - 2 * p:+.9f}, U = {u + 2 * uref:.1e}: {verdict(o - 2 * p, u + 2 * uref)}")
    print("")
    if len(found) == len(ROWS) and all(ps1v["rows"][k]["has_value"] for k in ("3Po", "3Do", "1Po", "1Do")):
        print("2. Exploratory: E_SE(2^3P) by C0's code on the printed formula and Tables 2-4, with all seven printed spin")
        print("   rows replaced by ours (PS1's Q_B and Q_C rows once, PS2's Q_D rows twice, as the derived formula says;")
        print("   NOTES 10c, 10f). Every other input is printed, including S_HR.")
        inp, t5, _ = c0.load_inputs(records)
        printed_t5 = t5[(c0.T5_ROWS["E_SE"], "2^3P")]["value"]
        inp2 = copy.deepcopy(inp)
        bc = [f"{ps1v['rows'][k]['value']:.12f}" for k in ("3Po", "3Do", "1Po", "1Do")]
        dd = [f"{found[k][0]:.12f}" for k, *_ in ROWS]
        inp2["2^3P"]["spin_rows"] = bc + dd
        inp2["2^3P"]["spin_rows_D"] = dd
        e = c0.evaluate_state(inp2, "2^3P", variant="D_rows_twice", spin_factor=1)["E_SE"]
        u_rows = ps1v["sum"]["u"] + 2 * sum(found[k][1] for k in found)
        mid, rad = float(e.mid()), float(e.rad())
        uref5 = float(c0.half_ulp(printed_t5))
        d = mid - float(printed_t5)
        U = u_rows + rad + uref5
        print(f"   with our seven rows: {mid:.6f} (u {u_rows:.1e} from our rows, + {rad:.1e} from the printed inputs' rounding)")
        print(f"   Table 5:             {printed_t5}")
        print(f"   ours - Table 5 = {d:+.6f}, U = {U:.1e}: {verdict(d, U)} (exploratory: every other input is printed)")
        sp = sum(float(v) for v in inp["2^3P"]["spin_rows"]) + sum(float(v) for v in inp["2^3P"]["spin_rows_D"])
        so = sum(float(v) for v in bc) + 2 * sum(float(v) for v in dd)
        print(f"   the spin part of E_SE^sec by the derived formula: ours {so:+.6f}; the printed rows read the same way "
              f"{sp:+.6f};")
        print(f"   the printed rows all counted twice (Table 5's reading) "
              f"{2 * sum(float(v) for v in inp['2^3P']['spin_rows']):+.6f}")
    print("")
    print("Reading. See helium/w5/NOTES.md section 15 (written after this output). Not blind; not checked by W5c.")


if __name__ == "__main__":
    main()
