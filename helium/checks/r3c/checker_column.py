"""R3c (blind checker), run 34: my column of the comparison table (NOTES.md 8ch, step 1), fixed before any lead or published
value is opened.

Collects every value of mine that the comparisons need, with its u, units, row convention and claim, from my own rules'
output files only (it reads no published or lead value). Every number is an estimate, except -E_Dirac(He⁺ 1s) = 4 (exact).
The blindness of each term is step 2 of 8ch (from NOTES.md section 0, read in full); the field stays None until then.

Run from the repository root:  python helium/checks/r3c/checker_column.py   (-> out/checker_column.json)
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")

ROW = "He(2³S) minus He⁺(1s)"
ATOM = "He(2³S) alone"


def _read(path):
    with open(path) as fh:
        return json.load(fh)


def _need(d, name, key="outcome"):
    if d.get(key) != "value":
        raise ValueError(f"{name}: no value")
    return d


def entry(term, value, u, units, convention, claim, source):
    value, u = float(value), float(u)
    if not (u >= 0):
        raise ValueError(f"{term}: bad u")
    return {"term": term, "value": value, "u": u, "units": units, "convention": convention, "claim": claim, "source": source,
            "blind": None}


def column(here=HERE):
    out = os.path.join(here, "out")
    rows = []
    # infinite mass, m alpha^6, P06 Table II layout (m6_total.py)
    m6 = _read(os.path.join(out, "m6_total.json"))
    for t in ("E_Q", "E'_A", "E_B", "E_C", "E_D", "-E_Dirac(He+)", "E_R1", "E_R2"):
        r = m6["rows"][t]
        rows.append(entry(t, r["value"], r["u"], "m alpha^6", ROW, "P-110", "out/m6_total.json"))
    for t in ("Subtotal", "Total"):
        rows.append(entry(f"m alpha^6 {t}", m6[t]["value"], m6[t]["u"], "m alpha^6", ROW, "P-110", "out/m6_total.json"))
    e4 = _read(os.path.join(here, "results_m6.json"))["E^(4) (He 2^3S, spin-independent)"]
    rows.append(entry("E^(4) (spin-independent Breit-Pauli)", e4["value"], e4["u"], "m alpha^4", ATOM, "P-110",
                      "results_m6.json"))
    # m alpha^5, infinite mass
    lk = _need(_read(os.path.join(out, "lk_rule2.json")), "rule LK-2")
    rows.append(entry("ln k0", lk["V"], lk["u"], "1", ATOM, "P-110", "out/lk_rule2.json"))
    m5 = _read(os.path.join(out, "m5_row.json"))
    rows.append(entry("m alpha^5 row A", m5["A"], m5["u_A"], "m alpha^5", ROW, "P-110", "out/m5_row.json"))
    rows.append(entry("m alpha^5 row B (of ln alpha^-2)", m5["B"], m5["u_B"], "m alpha^5", ROW, "P-110", "out/m5_row.json"))
    # recoil: nonrelativistic m/M series, m alpha^4, m alpha^5
    mp = _need(_read(os.path.join(out, "mp_rule1.json")), "rule MP-1")
    rows.append(entry("eps1 = <p1.p2>", mp["eps1"], mp["u_eps1"], "m alpha^2 per unit m/M", ATOM, "P-112",
                      "out/mp_rule1.json"))
    rows.append(entry("eps2 = eps''(0)/2", mp["eps2"], mp["u_eps2"], "m alpha^2 per unit (m/M)^2", ATOM, "P-112",
                      "out/mp_rule1.json"))
    r4 = _need(_read(os.path.join(out, "r4_rule3.json")), "rule MR4-3")
    rows.append(entry("E^(4,1)", r4["E41"], r4["u"], "m alpha^4 per unit m/M", ROW + " (He⁺ part 0)", "P-113",
                      "out/r4_rule3.json"))
    m5r = _read(os.path.join(out, "m5r_row.json"))
    rows.append(entry("m alpha^5 recoil row A1", m5r["A1"], m5r["u_A1"], "m alpha^5 per unit m/M", ROW, "P-114",
                      "out/m5r_row.json"))
    rows.append(entry("m alpha^5 recoil row B1 (of ln alpha^-2)", m5r["B1"], m5r["u_B1"], "m alpha^5 per unit m/M", ROW,
                      "P-114", "out/m5r_row.json"))
    lkm = _need(_read(os.path.join(out, "lkm_rule2.json")), "rule LK-M2")
    rows.append(entry("ln(k0)_M", lkm["V"], lkm["u"], "per unit m/M", ATOM, "P-114", "out/lkm_rule2.json"))
    # m alpha^6 recoil: PYP16's E_i to E_vii (atom) and the row (m6r_row.py)
    m6r = _read(os.path.join(out, "m6r_row.json"))
    claims = {"E_i": "P-124", "E_ii": "P-121", "E_iii": "P-118", "E_iv": "P-122", "E_v": "P-116", "E_vi": "P-117",
              "E_vii": "P-115"}
    for t, c in claims.items():
        p = m6r["parts (atom)"][t]
        rows.append(entry(t, p["value"], p["u"], "m alpha^6 per unit m/M", ATOM, c, "out/m6r_row.json"))
    rows.append(entry("E_vii row", m6r["E_vii row"], m6r["u_vii"], "m alpha^6 per unit m/M", ROW, "P-115",
                      "out/m6r_row.json"))
    rows.append(entry("m alpha^6 recoil row", m6r["row He(2³S) - He⁺(1s)"], m6r["u"], "m alpha^6 per unit m/M", ROW, "P-125",
                      "out/m6r_row.json"))
    names = [r["term"] for r in rows]
    if len(set(names)) != len(names):
        raise ValueError("duplicate term")
    return rows


def main():
    rows = column()
    res = {"what": "R3c's column of the comparison table (NOTES.md 8ch step 1); my values only, estimates except -E_Dirac",
           "rows": rows}
    with open(os.path.join(OUT, "checker_column.json"), "w") as fh:
        json.dump(res, fh, indent=1, ensure_ascii=False)
    for r in rows:
        print(f"{r['term']:<42} {r['value']:>22.12g} {r['u']:>10.2g}  {r['units']:<28} {r['claim']}")


if __name__ == "__main__":
    main()
