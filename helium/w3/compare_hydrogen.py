#!/usr/bin/env python3
"""Task W3, step 2: compare the hydrogen-like 1s results of rule H with the published one-electron values.

    python helium/w3/compare_hydrogen.py        # writes helium/w3/compare_hydrogen_output.txt

Run only after hydrogen_el_Z1.json and hydrogen_el_Z2.json are committed and pushed (rule R0).
This is the built-in one-electron check of PREREGISTRATION.md section 3, not the preregistered test of H1.

Rule (section 2): U = u(ours) + u(reference); agree if |ours - reference| <= U, disagree if > 3U, otherwise
"in between". u(reference) is the printed uncertainty, or half a unit of the last printed digit where none
is printed (the convention of helium/w2/compare_w2.py).

Targets.
- JCP05 = arXiv:physics/0603123v1 (nrqed4.tex), Table I, row n = 1 (line 1244): beta_1, beta_2, beta_3 and
  L = beta_1 + beta_2 + beta_3 of the 1S state, typed in below. Read by C8's lead and by W3's lead; there is no
  blind transcription of this row yet. Relation (NOTES.md section 2): for an S state of charge 1,
  beta_1 = pi E_L1, beta_2 = pi E_L3 (quadrupole), beta_3 = pi E_L2 (current), from
  (alpha/pi) (Z alpha)^6 / n^3 beta_i = E_Li alpha^7 (JCP05 labels defbeta1 to defbeta3).
- PYP21 = arXiv:2103.01037v2, Table 5, E_L^(7) of He+(1S), from helium/targets/reference_values.yaml by location.

Also printed, as checks that use no published number: the scaling law between Z = 1 and Z = 2,
    E_Li(Z) = Z^6 E_Li(1) - c_i [ (C_i(Z)/2) ln^2 Z^2 + D_i(Z) ln Z^2 ],
which is YPP22b's definition of beta_Li (arXiv:2207.04722v1 lines 709-716) for a Z-independent beta.
"""
import json
import pathlib
import sys
from decimal import Decimal

import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "w2"))
import compare_w2  # noqa: E402
import hydrogen_el as hel  # noqa: E402

JCP05_1S = {  # printed value, printed uncertainty; JCP05 Table I, n = 1
    "beta_1": ("-3.26821321", "0.00000001"),
    "beta_2": ("-40.64702669", "0.00000001"),
    "beta_3": ("16.65533043", "0.00000001"),
    "L": ("-27.25990948", "0.00000001"),
}
OURS_FOR = {"beta_1": "E_L1", "beta_2": "E_L3", "beta_3": "E_L2"}


def main():
    mp.mp.dps = 40
    z1 = json.loads((HERE / "hydrogen_el_Z1.json").read_text())
    z2 = json.loads((HERE / "hydrogen_el_Z2.json").read_text())
    lines = ["W3 step 2: the one-electron limit against published values (section 2 rule; estimates)", ""]
    lines.append("%-22s %-26s %-10s %-18s %-10s %-11s %-9s %s" % ("quantity", "ours", "u(ours)", "reference", "u(ref)",
                                                                 "difference", "U", "verdict"))
    rows = []
    for name, (ref, uref) in JCP05_1S.items():
        if name == "L":
            ours, u = mp.mpf(z1["E_L"]["value"]) * mp.pi, mp.mpf(z1["E_L"]["u"]) * mp.pi
        else:
            p = z1["parts"][OURS_FOR[name]]
            ours, u = mp.mpf(p["value"]) * mp.pi, mp.mpf(p["u"]) * mp.pi
        rows.append((name + "(1S), JCP05", ours, u, mp.mpf(ref), mp.mpf(uref), "printed"))
    rec = compare_w2.find(compare_w2.load_targets(), "PYP21", "row '$E_L^{(7)}$', column 'He+(1S)'", state="He+(1S)")
    uref, how = compare_w2.reference_uncertainty(rec)
    rows.append(("E_L(He+ 1S), PYP21", mp.mpf(z2["E_L"]["value"]), mp.mpf(z2["E_L"]["u"]), mp.mpf(rec["value"]),
                 mp.mpf(str(uref)), how))
    for name, ours, u, ref, uref, how in rows:
        diff, U = ours - ref, u + uref
        v = compare_w2.verdict(Decimal(str(ours)), Decimal(str(u)), Decimal(str(ref)), Decimal(str(uref)))
        lines.append("%-22s %-26s %-10s %-18s %-10s %-11s %-9s %s" % (
            name, mp.nstr(ours, 16), mp.nstr(u, 2), mp.nstr(ref, 12), mp.nstr(uref, 2) + (" *" if how != "printed" else ""),
            mp.nstr(diff, 3), mp.nstr(U, 2), v))
    lines.append("  * no printed uncertainty: half a unit of the last printed digit")
    lines.append("")
    lines.append("Scaling law from Z = 1 to Z = 2 (no published number):")
    c2 = hel.constants(2)
    pref = {1: 2 / (3 * mp.pi), 2: 4 / (3 * mp.pi), 3: 2 / (3 * mp.pi)}
    ln4 = mp.log(4)
    for i in (1, 2, 3):
        C, D = (mp.mpf(str(hel.sp.N(c2[i][n], 40))) for n in ("C", "D"))
        pred = 64 * mp.mpf(z1["parts"]["E_L%d" % i]["value"]) - pref[i] * (C / 2 * ln4**2 + D * ln4)
        got = mp.mpf(z2["parts"]["E_L%d" % i]["value"])
        usum = 64 * mp.mpf(z1["parts"]["E_L%d" % i]["u"]) + mp.mpf(z2["parts"]["E_L%d" % i]["u"])
        lines.append("  E_L%d(Z=2): computed %s, from Z = 1 %s, difference %s (sum of u: %s)"
                     % (i, mp.nstr(got, 16), mp.nstr(pred, 16), mp.nstr(got - pred, 3), mp.nstr(usum, 2)))
    text = "\n".join(lines) + "\n"
    (HERE / "compare_hydrogen_output.txt").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
