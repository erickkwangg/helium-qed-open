#!/usr/bin/env python3
"""Task R3 (W2), run 2: a tighter own value of ln k0 of the hydrogen-like 1s state (units of Z^2 Ry),
for the tail correction of the helium Bethe logarithm (ladder_reference.py) and the He+ subtraction.

    python helium/w2/hydrogen_1s_long.py        # writes helium/w2/hydrogen_1s_long.json

As hydrogen_1s.py (run 1), with six powers per rung, longer ladders (alpha = 2^j / 2 for 34, 38
and 42 rungs) and the Lanczos solver at 768 bits. Value: the longest ladder. Uncertainty u
(PREREGISTRATION.md section 2, estimate): twice the change between the two longest ladders.
The literature value (Drake and Swainson 1990) is printed next to it for the reader, not used.
"""
import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import hydrogen_bethe as hb  # noqa: E402

rows = []
for steps in (34, 38, 42):
    r = hb.hydrogen_bethe("1s", 1, (1, 2), (2, 1), steps, 6, prec=768, solver="lanczos")
    rows.append({"steps": steps, "powers": 6, "n": r["n"], "lnk0": r["lnk0"].str(20, radius=False),
                 "D_rel": float(1 - r["D"] / r["D_exact"]), "checks": r["checks"]})
    print(rows[-1], flush=True)
u = 2 * abs(float(rows[-1]["lnk0"]) - float(rows[-2]["lnk0"]))
out = {"label": "estimate; u = twice the change between the two longest ladders",
       "values": {"lnk0_1s": rows[-1]["lnk0"]}, "u": {"lnk0_1s": f"{u:.2e}"},
       "literature": hb.REFERENCE["1s"], "runs": rows}
(pathlib.Path(__file__).resolve().parent / "hydrogen_1s_long.json").write_text(json.dumps(out, indent=1) + "\n")
