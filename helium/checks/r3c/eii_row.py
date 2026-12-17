"""R3c (blind checker), run 24: E_ii and E_iii of PYP16 (arXiv:1610.04060v1, eq. labels `Eii`, `Eiii`) for 2³S, formed as NOTES.md
8au and 8av fix them: E_ii = -5 E_B + D_B + X_B, E_iii = -5 E_C + D_C + X_C, with E_B, E_C from rules EB-2, EC-2, X_B, X_C from
rule XBC-2, and D_X from rule DX-1 if DX-1 gives it, else from rule DX-2; run 26: D_B from rule DX-3 (NOTES.md 8be, the response
space with chi_s' and its first-order partner) when DX-3 gives a value; run 27: from rule DX-4 (NOTES.md 8bg) when DX-4 gives
one; X_B from rule XBC-3 (NOTES.md 8bh) when XBC-3 gives one. u is added linearly (5 u_X for the first part).
Units: m alpha^6 per unit m/M, the atom's level (the He+(1s) part of E_i + ... + E_vi is zero, NOTES.md 8aq). Estimates.
Nothing here reads a published or lead value.

Run from the repository root:  python helium/checks/r3c/eii_row.py      (-> out/eii_eiii.json)
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")


def _load(name):
    path = os.path.join(OUT, name)
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        return json.load(fh)


def pick_d(term, dx1, dx2, dx3=None, dx4=None):
    """D_X and its rule: for D_B, DX-4's value if it has one (run 27, NOTES.md 8bg), else DX-3's; else DX-1's value if it has
    one, else DX-2's (None if neither)."""
    if term == "B" and dx4 is not None and dx4["D_B"]["value"] is not None:
        return dx4["D_B"]["value"], dx4["D_B"]["u"], "DX-4"
    if term == "B" and dx3 is not None and dx3["D_B"]["value"] is not None:
        return dx3["D_B"]["value"], dx3["D_B"]["u"], "DX-3"
    r = dx1["D_" + term]
    if r["value"] is not None:
        return r["value"], r["u"], "DX-1"
    if dx2 is not None and dx2["D_" + term]["value"] is not None:
        return dx2["D_" + term]["value"], dx2["D_" + term]["u"], "DX-2"
    return None, None, None


def pick_x(term, x2, x3=None):
    """X_X and its rule: for X_B, rule XBC-3's value (chi_s' in the response, NOTES.md 8bh) if it has one; else XBC-2's."""
    if term == "B" and x3 is not None and x3["X_B"]["value"] is not None:
        return x3["X_B"]["value"], x3["X_B"]["u"], "XBC-3"
    return x2["X_" + term]["value"], x2["X_" + term]["u"], "XBC-2"


def form(eb2, ec2, x2, dx1, dx2, dx3=None, dx4=None, x3=None):
    out = {}
    for term, base in (("B", eb2), ("C", ec2)):
        EX, uX = base["V"], base["u"]
        X, uXX, xrule = pick_x(term, x2, x3)
        D, uD, rule = pick_d(term, dx1, dx2, dx3, dx4)
        name = "E_ii" if term == "B" else "E_iii"
        parts = {f"-5 E_{term}": [-5 * EX, 5 * uX], f"D_{term} ({rule})": [D, uD], f"X_{term} ({xrule})": [X, uXX]}
        if D is None or X is None:
            out[name] = {"value": None, "parts": parts}
            continue
        out[name] = {"value": -5 * EX + D + X, "u": 5 * uX + uD + uXX, "parts": parts}
    return out


def main():
    res = form(_load("eb_rule2.json"), _load("ec_rule2.json"), _load("xbc_rule2.json"), _load("dx_rule1.json"),
               _load("dx_rule2.json"), _load("dx_rule3.json"), _load("dx_rule4.json"), _load("xbc_rule3.json"))
    res = {"what": "E_ii, E_iii of PYP16 for 2³S (NOTES.md 8au, 8av), m alpha^6 per unit m/M, atom's level", **res}
    print(json.dumps(res, indent=1))
    with open(os.path.join(OUT, "eii_eiii.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
