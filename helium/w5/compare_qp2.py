#!/usr/bin/env python3
"""W5 run 30: compare rule QP2's Q57 of 2^3P (qp2_value.json) with rule QP1's value and with PYP21 Table 4.

Run only after qp2_value.json was pushed.

  python helium/w5/compare_qp2.py > helium/w5/compare_qp2_output.txt

1. QP2 against QP1 (qp1_value.json, the row Omega = 16, order 10): both are ours, from the same code on the same
   states, so this asks only whether QP1's u covered the rest of its quadrature-order convergence
   (|diff| <= u(QP2) + u(QP1)).
2. Exploratory (H5 compared Q57 with Table 4 before W5 started): QP2 against PYP21 = arXiv:2103.01037v2
   Table 4 (oprsQ1), row Q57, column 2^3P, read from helium/targets/reference_values.yaml (S3's
   transcription, checked blind by S4) with C0's reader. Section 2 rule, U = u(ours) + half a unit of the
   printed last digit (Table 4 states no uncertainty).
3. What the change from QP1's value does to E_SE, E_VP and the total of 2^3P: rule S10 (s10_values.json), if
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

STATE = "2^3P"


def printed_q57(records):
    rec = [r for r in c0.pyp21(records, 4) if r["state"] == STATE and r["quantity"].startswith("$Q_{57}$")]
    assert len(rec) == 1, rec
    return rec[0]


def main():
    qp2 = json.loads((HERE / "qp2_value.json").read_text())
    print("W5 run 30: rule QP2's Q57 of 2^3P against rule QP1's value and against PYP21 Table 4")
    print("Ours: helium/w5/qp2_value.json (pushed before this script was run). Estimates.")
    if qp2.get("value") is None:
        print("Rule QP2 gives no value; nothing to compare.")
        return 0
    o, u = float(qp2["value"]), float(qp2["u"])
    qp1 = json.loads((HERE / "qp1_value.json").read_text())
    h, uh = float(qp1["value"]), float(qp1["u"])
    print("")
    print("1. QP2 against QP1 (both ours; does QP1's u cover the rest of its quadrature-order convergence?)")
    print(f"   QP2 {o:.10f} (u {u:.2e}: basis {qp2['u_parts']['basis']:.2e}, order {qp2['u_parts']['quadrature_order']:.2e})")
    print(f"   QP1 {h:.10f} (u {uh:.2e}: basis {qp1['u_parts']['basis']:.2e}, order {qp1['u_parts']['quadrature_order']:.2e})")
    d = o - h
    print(f"   QP2 - QP1 = {d:+.3e}; u(QP2) + u(QP1) = {u + uh:.2e}: "
          f"{'within' if abs(d) <= u + uh else 'NOT within'}; |diff| / u(QP1) = {abs(d) / uh:.2f}")
    print("")
    records = c0.load_records()
    rec = printed_q57(records)
    printed = rec["value"]
    half = 0.5 * 10 ** (-len(printed.split(".")[1]))
    dp = o - float(printed)
    U = u + half
    print("2. Exploratory: QP2 against PYP21 Table 4 (H5 compared Q57 with Table 4 before W5 started)")
    print(f"   record: {rec['location']} ({rec['arxiv']})")
    print(f"   ours {o:.10f} (u {u:.2e}); printed {printed} (u(ref) {half:.1e}, half a unit)")
    print(f"   ours - printed = {dp:+.3e}, U = {U:.2e}: {verdict(dp, U)}; |diff| / U = {abs(dp) / U:.2f}")
    hp = h - float(printed)
    print(f"   (QP1's value: ours - printed = {hp:+.3e}, U = {uh + half:.2e}: {verdict(hp, uh + half)})")
    print("")
    s10p = HERE / "s10_values.json"
    khz = 1000 * float(json.loads((HERE / "s7_values.json").read_text())["constants"]["unit_MHz"])
    print(f"3. What the change does to 2^3P's E_SE, E_VP and total (units alpha^7 m; 1 alpha^7 m = {khz:.4f} kHz,")
    print("   rule S5's constants)")
    if s10p.exists():
        s10 = json.loads(s10p.read_text())["values"][STATE]
        for k in ("E_SE", "E_VP"):
            t = s10["terms"][k]
            print(f"   {k}: change {t['change']} ({float(t['change']) * khz:+.4f} kHz); u {t['replaces_u_num']} -> "
                  f"{t['u_num']} (rule S10)")
        t = s10["total"]
        dt = float(t["A_T"]) - float(t["replaces_A_T"])
        print(f"   total A_T: {t['replaces_A_T']} -> {t['A_T']} ({dt * khz:+.4f} kHz); joint u "
              f"{t['replaces_u_num_joint']} -> {t['u_num_A_T_joint']} (rule S10), in kHz "
              f"{float(t['replaces_u_num_joint']) * khz:.2f} -> {float(t['u_num_A_T_joint']) * khz:.2f}")
    else:
        s7 = json.loads((HERE / "s7_values.json").read_text())["values"][STATE]["budget"]["Q57"]
        print(f"   rule S10 not applied yet; S7's derivative of the total in Q57 is {s7['dE_dx']:.4f}, "
              f"so the total moves by {s7['dE_dx'] * d:+.3e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
