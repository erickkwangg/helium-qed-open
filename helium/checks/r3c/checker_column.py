"""R3c (blind checker), run 34: my column of the comparison table (NOTES.md 8ch, step 1), fixed before any lead or published
value is opened.

Collects every value of mine that the comparisons need, with its u, units, row convention and claim, from my own rules'
output files only (it reads no published or lead value). Every number is an estimate, except -E_Dirac(He⁺ 1s) = 4 (exact).
The blindness of each term (step 2 of 8ch) is BLIND below, written in run 34 from NOTES.md section 0 read in full (runs 1 to 33):
for each term, what I had seen of the lead's value ("lead") and of the published value ("published") before computing it.

Run from the repository root:  python helium/checks/r3c/checker_column.py   (-> out/checker_column.json)
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")

ROW = "He(2³S) minus He⁺(1s)"

_P06 = "not blind: P06's Table II was read with its formulas in run 1 (section 0, first paragraph)"
_REC = ("not blind: the lead's 'two recoil rows' with u (breaches 3 to 6); which two is not recorded, so every recoil row is "
        "marked")
_P21 = "signs and digit counts only: PYP21's sixth table printed with every digit masked (run 18)"
BLIND = {
    "E_Q": ("blind", _P06), "E'_A": ("no number; the lead's verdicts seen ('agrees'; an older row 'in between', breaches 4, 7)", _P06),
    "E_B": ("blind", _P06), "E_C": ("blind", _P06), "E_D": ("blind", _P06 + "; its row again in run 10"),
    "-E_Dirac(He+)": ("exact", "exact"), "E_R1": ("blind", _P06), "E_R2": ("blind", _P06),
    "m alpha^6 Subtotal": ("blind", _P06),
    "m alpha^6 Total": ("not blind: the lead's m alpha^6 total with u (breaches 3, 5, 6)", _P06),
    "E^(4) (spin-independent Breit-Pauli)": ("blind", "P06 read in full in run 1; whether it prints E^(4) is not recorded"),
    "ln k0": ("not blind: the lead's value and u (breaches 3 to 6), its method (breach 7)",
              "not strictly blind: my training memory holds it to about four digits (run 15)"),
    "m alpha^5 row A": ("not blind: the lead's m alpha^5 total (breaches 3, 5, 6)",
                        "not blind: eight alpha^5 rows of PPY17's tables printed by a grep (run 15)"),
    "m alpha^5 row B (of ln alpha^-2)": ("not blind: the lead's m alpha^5 total (breaches 3, 5, 6)",
                                         "not blind: eight alpha^5 rows of PPY17's tables printed by a grep (run 15)"),
    "eps1 = <p1.p2>": (_REC, _P21), "eps2 = eps''(0)/2": (_REC, _P21), "E^(4,1)": (_REC, _P21),
    "m alpha^5 recoil row A1": (_REC, _P21), "m alpha^5 recoil row B1 (of ln alpha^-2)": (_REC, _P21),
    "ln(k0)_M": ("blind", "blind"),
    "E_i": ("not blind: the lead's value (breach 1), its u, U and difference (breaches 4, 5)", "blind"),
    "E_ii": ("not blind: two trial numbers of the lead (breach 4)", "blind"),
    "E_iii": ("not blind: the lead's value, u and verdict 'disagree' (breaches 2, 4, 7)",
              "not blind: PYP16's printed value (breach 7)"),
    "E_iv": ("not blind: the lead's value, u and verdict (run 28)", "not blind: the published value and u (run 28)"),
    "E_v": ("not blind as to size: E_v and E_vi cancel to about two per cent (breach 8); sizes of the six smaller parts "
            "(breach 4)", "blind"),
    "E_vi": ("not blind as to size: E_v and E_vi cancel to about two per cent (breach 8); sizes of the six smaller parts "
             "(breach 4)", "blind"),
    "E_vii": ("not blind: the lead's value, u and verdict (breach 7)", "not blind: PYP16's E_vii row (breach 10)"),
    "E_vii row": ("not blind: the lead's E_vii (breach 7)", "not blind: PYP16's E_vii row (breach 10)"),
    "m alpha^6 recoil row": ("not blind: the lead's row (breach 1)", _P21),
}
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
    lead, pub = BLIND.get(term, (None, None))
    return {"term": term, "value": value, "u": u, "units": units, "convention": convention, "claim": claim, "source": source,
            "blind": {"lead": lead, "published": pub}}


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
    if set(names) != set(BLIND):
        raise ValueError(f"blindness missing or extra: {sorted(set(names) ^ set(BLIND))}")
    return rows


def main():
    rows = column()
    res = {"what": "R3c's column of the comparison table (NOTES.md 8ch steps 1 and 2); my values only, estimates except -E_Dirac; "
                   "blind: what I had seen of the lead's and the published value (NOTES.md section 0)",
           "rows": rows}
    with open(os.path.join(OUT, "checker_column.json"), "w") as fh:
        json.dump(res, fh, indent=1, ensure_ascii=False)
    for r in rows:
        print(f"{r['term']:<42} {r['value']:>22.12g} {r['u']:>10.2g}  {r['units']:<28} {r['claim']}")


if __name__ == "__main__":
    main()
