#!/usr/bin/env python3
"""W5 run 29: compare rule QS1's Q57 of 2^3S (qs1_value.json) with H5's value and with PYP21 Table 4.

Run only after qs1_value.json was pushed.

  python helium/w5/compare_qs1.py > helium/w5/compare_qs1_output.txt

1. QS1 against H5's value (helium/checks/h5/assemble_h5.json, the row Omega = 12, order 10 of q57_log.py):
   both are ours, from the same code on the same states, so this asks only whether H5's u covered the rest of
   its quadrature-order convergence (|diff| <= u(QS1) + u(H5)).
2. Exploratory (H5 compared Q57 with Table 4 before W5 started): QS1 against PYP21 = arXiv:2103.01037v2
   Table 4 (oprsQ1), row Q57, column 2^3S, read from helium/targets/reference_values.yaml (S3's
   transcription, checked blind by S4) with C0's reader. Section 2 rule, U = u(ours) + half a unit of the
   printed last digit (Table 4 states no uncertainty).
3. What the change from H5's value does to E_SE, E_VP and the total of 2^3S: rule S9 (s9_values.json), if
   it has been applied; otherwise the derivatives stored by rules S5 to S7.
"""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c0"))
import c0_reassemble as c0  # noqa: E402
from compare_sh1 import verdict  # noqa: E402

STATE = "2^3S"


def printed_q57(records):
    rec = [r for r in c0.pyp21(records, 4) if r["state"] == STATE and r["quantity"].startswith("$Q_{57}$")]
    assert len(rec) == 1, rec
    return rec[0]


def main():
    qs1 = json.loads((HERE / "qs1_value.json").read_text())
    print("W5 run 29: rule QS1's Q57 of 2^3S against H5's value and against PYP21 Table 4")
    print("Ours: helium/w5/qs1_value.json (pushed before this script was run). Estimates.")
    if qs1.get("value") is None:
        print("Rule QS1 gives no value; nothing to compare.")
        return 0
    o, u = float(qs1["value"]), float(qs1["u"])
    h5 = json.loads((ROOT / "helium" / "checks" / "h5" / "assemble_h5.json").read_text())[STATE]["operators"]["Q57"]
    h, uh = float(h5["ours"]), float(h5["u"])
    print("")
    print("1. QS1 against H5 (both ours; does H5's u cover the rest of its quadrature-order convergence?)")
    print(f"   QS1 {o:.10f} (u {u:.2e}: basis {qs1['u_parts']['basis']:.2e}, order {qs1['u_parts']['quadrature_order']:.2e})")
    print(f"   H5  {h:.10f} (u {uh:.2e})")
    d = o - h
    print(f"   QS1 - H5 = {d:+.3e}; u(QS1) + u(H5) = {u + uh:.2e}: "
          f"{'within' if abs(d) <= u + uh else 'NOT within'}; |diff| / u(H5) = {abs(d) / uh:.2f}")
    print("")
    records = c0.load_records()
    rec = printed_q57(records)
    printed = rec["value"]
    half = 0.5 * 10 ** (-len(printed.split(".")[1]))
    dp = o - float(printed)
    U = u + half
    print("2. Exploratory: QS1 against PYP21 Table 4 (H5 compared Q57 with Table 4 before W5 started)")
    print(f"   record: {rec['location']} ({rec['arxiv']})")
    print(f"   ours {o:.10f} (u {u:.2e}); printed {printed} (u(ref) {half:.1e}, half a unit)")
    print(f"   ours - printed = {dp:+.3e}, U = {U:.2e}: {verdict(dp, U)}; |diff| / U = {abs(dp) / U:.2f}")
    hp = h - float(printed)
    print(f"   (H5's value: ours - printed = {hp:+.3e}, U = {uh + half:.2e}: {verdict(hp, uh + half)})")
    print("")
    s9p = HERE / "s9_values.json"
    khz = 1000 * float(json.loads((HERE / "s7_values.json").read_text())["constants"]["unit_MHz"])
    print(f"3. What the change does to 2^3S's E_SE, E_VP and total (units alpha^7 m; 1 alpha^7 m = {khz:.4f} kHz,")
    print("   rule S5's constants)")
    if s9p.exists():
        s9 = json.loads(s9p.read_text())["values"][STATE]
        for k in ("E_SE", "E_VP"):
            t = s9["terms"][k]
            print(f"   {k}: change {t['change']} ({float(t['change']) * khz:+.4f} kHz); u {t['replaces_u_num']} -> "
                  f"{t['u_num']} (rule S9)")
        t = s9["total"]
        dt = float(t["A_T"]) - float(t["replaces_A_T"])
        print(f"   total A_T: {t['replaces_A_T']} -> {t['A_T']} ({dt * khz:+.4f} kHz); joint u "
              f"{t['replaces_u_num_joint']} -> {t['u_num_A_T_joint']} (rule S9), in kHz "
              f"{float(t['replaces_u_num_joint']) * khz:.2f} -> {float(t['u_num_A_T_joint']) * khz:.2f}")
    else:
        s7 = json.loads((HERE / "s7_values.json").read_text())["values"][STATE]["budget"]["Q57"]
        print(f"   rule S9 not applied yet; S7's derivative of the total in Q57 is {s7['dE_dx']:.4f}, "
              f"so the total moves by {s7['dE_dx'] * d:+.3e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
