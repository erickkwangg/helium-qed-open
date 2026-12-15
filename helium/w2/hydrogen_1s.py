#!/usr/bin/env python3
"""Task R3 (W2): this project's own ln k0 of the hydrogen-like 1s state (in units of Z^2 Ry), for the
He+ subtraction in the m alpha^5 ionization energy.

    python helium/w2/hydrogen_1s.py        # writes helium/w2/hydrogen_1s.json

Pseudostate sum of hydrogen_bethe.py on the ladder alpha = 2^j / 2, five powers per rung (the
stable choice of ladder_study.py), for 30, 32 and 34 rungs. Value: the longest ladder. Uncertainty
u (PREREGISTRATION.md section 2, estimate): twice the change between the two longest ladders.
The literature value (Drake and Swainson 1990) is printed next to it for the reader, not used.
"""
import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import hydrogen_bethe as hb  # noqa: E402

rows = []
for steps in (30, 32, 34):
    r = hb.hydrogen_bethe("1s", 1, (1, 2), (2, 1), steps, 5, prec=640)
    rows.append({"steps": steps, "n": r["n"], "lnk0": r["lnk0"].str(20, radius=False),
                 "D_rel": float(1 - r["D"] / r["D_exact"]), "checks": r["checks"]})
    print(rows[-1], flush=True)
u = 2 * abs(float(rows[-1]["lnk0"]) - float(rows[-2]["lnk0"]))
out = {"label": "estimate; u = twice the change between the two longest ladders",
       "values": {"lnk0_1s": rows[-1]["lnk0"]}, "u": {"lnk0_1s": f"{u:.2e}"},
       "literature": hb.REFERENCE["1s"], "runs": rows}
(pathlib.Path(__file__).resolve().parent / "hydrogen_1s.json").write_text(json.dumps(out, indent=1) + "\n")
