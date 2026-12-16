#!/usr/bin/env python3
"""Task R3 (W2), run 20: the m alpha^6 recoil row of helium 2^3S (the coefficient of m/M at order
m alpha^6, as a contribution to the ionization energy): the seven parts of PYP16 (arXiv:1610.04060v1,
Table 3) together, from this project's own values. Estimates.

    python helium/w2/e6_recoil_total_23S.py       # writes e6_recoil_23S.json and .txt

STATEMENT, written before the row was formed by this script and before it was compared (run 20,
2026-12-16, after the comparison of E_i):
- Value: the sum of the project's seven parts (E_i: e6_recoil_i_23S.json, the outcome of rule 2;
  E_ii, E_iii: e6_recoil_ii_iii_23S.json; E_iv: e6_recoil_iv_23S.json; E_v: e6_recoil_v_23S.json;
  E_vi: e6_recoil_vi_23S.json; E_vii: e6_recoil_vii_23S.json), in units of m alpha^6 (m/M), times
  the kHz per unit that e6_recoil_vii_23S.json stores (run 13), in MHz.
- u: the seven u added linearly, times the same factor.
- No value if a part is missing.
- Known when this was written (the agent was not blind): all seven values and their sum by hand,
  -11.718 97, which is -29.976 kHz, and the printed row of PYP21 Table 6, -0.030 MHz. So the outcome
  of the comparison was known; this script adds no new information beyond the seven parts.
- E_iii: our own value (-0.002 441) is used. The printed one is 0.025 11; the gap is the sign of
  one term and is an open question (NOTES.md 24e). THIS ROW CANNOT TELL THE TWO APART: the gap is
  0.07 kHz and the row's last printed digit is 1 kHz.
- E_vii: with the contact operators H_8 and H_9 as PYP16 prints them (NOTES.md 19f). With a factor pi
  in them the row would move by -5.82 kHz; that form is stored in e6_recoil_vii_23S.json, labelled,
  and is not formed here.
- The ion. The row is a contribution to the ionization energy, helium minus He+(1s). E_vii is
  computed as that difference (NOTES.md 19e). E_i of a 1s ion is exactly zero (NOTES.md 25f).
  E_ii, E_iii and E_iv have no counterpart in a one-electron S state. E_v + E_vi of the ion is
  TAKEN AS ZERO, as PYP16's Table 3 does (it lists the atom's own E_v and E_vi); the two-body
  formula of hydrogen says it should be (NOTES.md 25f), and this project has not computed it.
"""

import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
PARTS = (("E_i", "e6_recoil_i_23S.json"), ("E_ii", "e6_recoil_ii_iii_23S.json"), ("E_iii", "e6_recoil_ii_iii_23S.json"),
         ("E_iv", "e6_recoil_iv_23S.json"), ("E_v", "e6_recoil_v_23S.json"), ("E_vi", "e6_recoil_vi_23S.json"),
         ("E_vii", "e6_recoil_vii_23S.json"))
OUT_JSON = HERE / "e6_recoil_23S.json"
OUT_TXT = HERE / "e6_recoil_23S.txt"


def parts():
    """{name: (value, u)} from the stored files; a part without a stored value is missing."""
    out = {}
    for key, filename in PARTS:
        path = HERE / filename
        data = json.loads(path.read_text()) if path.exists() else {}
        if "values" in data and key in data["values"]:
            out[key] = (float(data["values"][key]), float(data["u"][key]))
    return out


def total(values, khz_per_unit):
    """(sum, u of the sum, MHz, u in MHz), or None when a part is missing."""
    if any(key not in values for key, _ in PARTS):
        return None
    s = sum(values[key][0] for key, _ in PARTS)
    u = sum(values[key][1] for key, _ in PARTS)
    return s, u, s * khz_per_unit / 1000, u * khz_per_unit / 1000


def main():
    values = parts()
    khz = float(json.loads((HERE / "e6_recoil_vii_23S.json").read_text())["kHz_per_unit"])
    result = total(values, khz)
    data = {"state": "2^3S", "label": "the m alpha^6 recoil row of helium 2^3S from this project's seven parts of PYP16's "
                                      "alpha^6 m^2/M correction (e6_recoil_total_23S.py, run 20); helium minus He+(1s), with "
                                      "E_v + E_vi of the ion taken as zero; estimates; not blind",
            "parts": {k: {"value": v[0], "u": v[1]} for k, v in values.items()}, "kHz_per_unit": khz}
    lines = ["The m alpha^6 recoil row of helium 2^3S from the seven parts (task R3, run 20); estimates.", ""]
    for key, _ in PARTS:
        if key in values:
            lines.append(f"  {key:6s} {values[key][0]:16.9f}   u {values[key][1]:.2e}")
        else:
            lines.append(f"  {key:6s} missing")
    if result is None:
        lines.append("NO VALUE: a part is missing.")
    else:
        s, u, mhz, u_mhz = result
        data["values"] = {"E61": f"{s:.9f}", "E61_MHz": f"{mhz:.9f}"}
        data["u"] = {"E61": f"{u:.2e}", "E61_MHz": f"{u_mhz:.2e}"}
        lines.append(f"  sum    {s:16.9f}   u {u:.2e}   (m alpha^6 m/M)")
        lines.append(f"  = {mhz:.9f} MHz with u = {u_mhz:.2e} MHz   ({khz:.9f} kHz per unit)")
    OUT_JSON.write_text(json.dumps(data, indent=1) + "\n")
    text = "\n".join(lines) + "\n"
    OUT_TXT.write_text(text)
    sys.stdout.write(text)


if __name__ == "__main__":
    main()
