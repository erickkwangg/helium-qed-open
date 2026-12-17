"""R3c (blind checker), run 25: E_iv of PYP16 (arXiv:1610.04060v1, eq. label `Eiv`) for 2³S, formed as NOTES.md 8au and 8ba fix
it: E_iv = -5 E_D + D_D (no recoil term of H_D is printed), with E_D from rule ED-2 and D_D from rule DD-3 when it gives a
value (run 29, NOTES.md 8bm), else from rule DD-2 when it gives one (run 28, NOTES.md 8bk), otherwise from rule DD-1; u added
linearly
(5 u_D for the first part). Units: m alpha^6 per unit m/M, the atom's level (the He+(1s) part of E_i + ... + E_vi is zero,
NOTES.md 8aq). Estimates. Nothing here reads a published or lead value.

Run from the repository root:  python helium/checks/r3c/eiv_row.py      (-> out/eiv.json)
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")


def form(ed2, dd1, dd2=None, dd3=None):
    """Run 28: D_D from rule DD-2 (NOTES.md 8bk) when it gives a value, otherwise from rule DD-1. Run 29: rule DD-3's (8bm) first,
    when it gives a value."""
    ED, uD = ed2["V"], ed2["u"]
    if dd3 is not None and dd3.get("outcome") == "value":
        label, D, uDD = "D_D (DD-3)", dd3["V"], dd3["u"]
    elif dd2 is not None and dd2.get("outcome") == "value":
        label, D, uDD = "D_D (DD-2)", dd2["V"], dd2["u"]
    else:
        label, D, uDD = "D_D (DD-1)", dd1.get("value"), dd1.get("u_value")
    parts = {"-5 E_D (ED-2)": [-5 * ED, 5 * uD], label: [D, uDD]}
    if D is None:
        return {"E_iv": {"value": None, "parts": parts}}
    return {"E_iv": {"value": -5 * ED + D, "u": 5 * uD + uDD, "parts": parts}}


def main():
    with open(os.path.join(OUT, "ed_rule2.json")) as fh:
        ed2 = json.load(fh)
    with open(os.path.join(OUT, "dd_rule1.json")) as fh:
        dd1 = json.load(fh)
    later = []
    for name in ("dd_rule2.json", "dd_rule3.json"):
        d = None
        if os.path.exists(os.path.join(OUT, name)):
            with open(os.path.join(OUT, name)) as fh:
                d = json.load(fh)
        later.append(d)
    res = {"what": "E_iv of PYP16 for 2³S (NOTES.md 8au, 8ba, 8bk, 8bm), m alpha^6 per unit m/M, atom's level",
           **form(ed2, dd1, *later)}
    print(json.dumps(res, indent=1))
    with open(os.path.join(OUT, "eiv.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
