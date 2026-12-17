"""R3c (blind checker), run 13: the subtotal and total of my infinite-mass m alpha^6 terms for helium 2³S, in the layout of P06's
Table II (arXiv:physics/0610122v3, table label TBL2): Subtotal = E_Q + E'_A + E_B + E_C + E_D - E_Dirac(He+), Total = Subtotal
+ E_R1 + E_R2, each row He(2³S) minus He+(1s) (NOTES.md section 1). Only my own values are read (results_m6.json and the rule
outputs out/ea_rule5.json, out/eb_rule2.json, out/ec_rule2.json, out/ed_rule2.json); no published or lead value.

Uncertainties add linearly (PREREGISTRATION.md section 2: numerical error estimates are not standard deviations). Every number
is an estimate, except -E_Dirac(He+) = Z^6/16 = 4, which is exact.
    python helium/checks/r3c/m6_total.py           # -> out/m6_total.json
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")

# run 14: E_D from rule ED-2 (NOTES.md 5ai), which replaces rule ED-1 (no value, 5af)
RULES = [("E'_A", "ea_rule5.json"), ("E_B", "eb_rule2.json"), ("E_C", "ec_rule2.json"), ("E_D", "ed_rule2.json")]
SUBTOTAL = ["E_Q", "E'_A", "E_B", "E_C", "E_D", "-E_Dirac(He+)"]
TOTAL = SUBTOTAL + ["E_R1", "E_R2"]


def rows():
    with open(os.path.join(HERE, "results_m6.json")) as fh:
        m6 = json.load(fh)
    out = {"E_Q": (m6["E_Q"]["value"], m6["E_Q"]["u"], "results_m6.json"),
           "E_R1": (m6["E_R1 (He - He+)"]["value"], m6["E_R1 (He - He+)"]["u"], "results_m6.json"),
           "E_R2": (m6["E_R2 (He - He+)"]["value"], m6["E_R2 (He - He+)"]["u"], "results_m6.json"),
           "-E_Dirac(He+)": (m6["-E_Dirac(He+ 1s) = Z^6/16"]["value"], 0.0, "exact")}
    for name, fn in RULES:
        p = os.path.join(OUT, fn)
        if not os.path.exists(p):
            continue
        with open(p) as fh:
            d = json.load(fh)
        if d.get("outcome") == "value":
            out[name] = (d["V"], d["u"], "out/" + fn)
    return out


def total(r):
    res = {"rows": {k: {"value": v, "u": u, "from": f} for k, (v, u, f) in r.items()}}
    for name, keys in (("Subtotal", SUBTOTAL), ("Total", TOTAL)):
        missing = [k for k in keys if k not in r]
        if missing:
            res[name] = {"missing": missing}
            continue
        res[name] = {"value": sum(r[k][0] for k in keys), "u": sum(r[k][1] for k in keys), "terms": keys}
    return res


def main():
    res = total(rows())
    res["note"] = "units m alpha^6; each row He(2³S) minus He+(1s); u added linearly; estimates (the He+ Dirac row exact)"
    with open(os.path.join(OUT, "m6_total.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    for k, v in res["rows"].items():
        print(f"{k:16s} {v['value']:+.9f}  u = {v['u']:.2e}")
    for k in ("Subtotal", "Total"):
        v = res[k]
        print(f"{k:16s} " + (f"{v['value']:+.9f}  u = {v['u']:.2e}" if "value" in v else f"missing {v['missing']}"))


if __name__ == "__main__":
    main()
