"""R3c (blind checker), run 35: the per-term comparison table, under the rule of NOTES.md 8cj (pushed before it runs).

Compares my column (`out/checker_column.json`, pushed in run 34, plus E_LG = 0 exact and PYP16's Subtotal from
`out/m6r_row.json`) with
- the published values of P06 Table II, K19 Table 1 and PYP16 Table 3, as transcribed in `helium/targets/reference_values.yaml`
  (claim T-003, checked in S4), read with S4's reader;
- the lead's values (R3's claims), from `out/lead_values.json` (written by `lead_values.py`), if that file exists.

Rule (PREREGISTRATION.md section 2): d = ours - ref, U = u(ours) + u(ref); agree if |d| <= U; disagree if |d| > 3U (to be
confirmed by the checker and the expert reviewer); in between otherwise. u(ref) is the stated uncertainty, 0 if none is
stated; then the verdict is also given with u(ref) = h, half a unit of the last printed digit (NOTES.md 8ch (ii)).
Every number of mine is an estimate except -E_Dirac(He+) = 4 and E_LG = 0 (exact).

Run from the repository root:  python helium/checks/r3c/compare_r3c.py   (-> out/compare_r3c.json, compare_r3c.md)
"""
import json
import os
import sys
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
REF_FILE = os.path.join(REPO, "helium", "targets", "reference_values.yaml")

# my term -> (source key, location in reference_values.yaml); NOTES.md 8cj (a) to (c)
_P06 = "Table 2 (TBL2), row '{}', column '2^3S'"
_PYP16 = "Table 3 (Es), row '{}', column '2^3S'"
PUBLISHED = [
    ("E_Q", "P06", _P06.format("$E_Q$")),
    ("E'_A", "P06", _P06.format("$E'_A$")),
    ("E_B", "P06", _P06.format("$E_B$")),
    ("E_C", "P06", _P06.format("$E_C$")),
    ("E_D", "P06", _P06.format("$E_D$")),
    ("-E_Dirac(He+)", "P06", _P06.format("$-E_{\\rm Dirac}({\\rm He}^+)$")),
    ("m alpha^6 Subtotal", "P06", _P06.format("Subtotal")),
    ("E_R1", "P06", _P06.format("$E_{R1}$")),
    ("E_R2", "P06", _P06.format("$E_{R2}$")),
    ("E_LG", "P06", _P06.format("$E_{LG}$")),
    ("m alpha^6 Total", "P06", _P06.format("Total")),
    ("ln k0", "K19", "Table 1 (tb:results), row '2', column 'n^3S'"),
    ("E_i", "PYP16", _PYP16.format("$E_\\textrm{i}$")),
    ("E_ii", "PYP16", _PYP16.format("$E_\\textrm{ii}$")),
    ("E_iii", "PYP16", _PYP16.format("$E_\\textrm{iii}$")),
    ("E_iv", "PYP16", _PYP16.format("$E_\\textrm{iv}$")),
    ("E_v", "PYP16", _PYP16.format("$E_\\textrm{v}$")),
    ("E_vi", "PYP16", _PYP16.format("$E_\\textrm{vi}$")),
    ("E_i + ... + E_vi", "PYP16", _PYP16.format("Subtotal")),
    ("E_vii row", "PYP16", _PYP16.format("$E_\\textrm{vii}$")),
    ("m alpha^6 recoil row", "PYP16", _PYP16.format("Sum")),
]

EXACT = {"-E_Dirac(He+)", "E_LG"}
DISAGREE = "disagree (> 3U), to be confirmed"


def half_unit(s):
    """h: half a unit of the last printed digit of the decimal string s."""
    e = Decimal(str(s).strip()).as_tuple().exponent
    return float(Decimal(5) * Decimal(10) ** (e - 1))


def verdict(d, U):
    ad = abs(d)
    if U == 0:
        return "agree" if ad == 0 else DISAGREE
    if ad <= U:
        return "agree"
    if ad > 3 * U:
        return DISAGREE
    return "in between"


def compare(term, mine, u_mine, ref, u_ref, h):
    """One row. u_ref None: not stated (then u_ref = 0, and the verdict with h is given too)."""
    d = mine - ref
    stated = u_ref is not None
    U = u_mine + (u_ref if stated else 0.0)
    row = {"term": term, "mine": mine, "u_mine": u_mine, "ref": ref, "u_ref": u_ref if stated else 0.0,
           "u_ref_stated": stated, "h": h, "d": d, "U": U, "d_over_U": (abs(d) / U if U > 0 else None),
           "verdict": verdict(d, U)}
    if not stated:
        Uh = u_mine + h
        row["U_with_h"] = Uh
        row["verdict_with_h"] = verdict(d, Uh)
    return row


def my_rows(here=HERE):
    col = json.load(open(os.path.join(here, "out", "checker_column.json")))["rows"]
    rows = {r["term"]: r for r in col}
    m6r = json.load(open(os.path.join(here, "out", "m6r_row.json")))
    rows["E_i + ... + E_vi"] = {"term": "E_i + ... + E_vi", "value": float(m6r["E_i + ... + E_vi (atom)"]),
                                "u": float(m6r["u_i_vi"]), "units": "m alpha^6 per unit m/M",
                                "convention": "He(2³S) alone = He(2³S) minus He⁺(1s) (the ion's sum is 0)",
                                "claim": "P-125", "blind": rows["E_i"]["blind"]}
    rows["E_LG"] = {"term": "E_LG", "value": 0.0, "u": 0.0, "units": "m alpha^6",
                    "convention": "zero for a triplet (P06 eq. label 08)", "claim": "P-110 (layout)",
                    "blind": {"lead": "exact", "published": "exact"}}
    return rows


def read_refs(path=REF_FILE):
    sys.path.insert(0, os.path.join(REPO, "helium", "targets"))
    from compare_transcriptions import read_lead
    from pathlib import Path
    recs = read_lead(Path(path))
    return {(r["key"], r["location"]): r for r in recs}


def published_table(mine, refs, mapping=PUBLISHED):
    out = []
    for term, key, loc in mapping:
        if (key, loc) not in refs:
            raise KeyError(f"no record {key} {loc}")
        if term not in mine:
            raise KeyError(f"no value of mine for {term}")
        r, m = refs[(key, loc)], mine[term]
        u_ref = float(r["uncertainty"]) if str(r.get("uncertainty", "")).strip() else None
        row = compare(term, float(m["value"]), float(m["u"]), float(r["value"]), u_ref, half_unit(r["value"]))
        row.update({"ref_source": f"{key} ({r['arxiv']}) {loc}", "ref_printed": r["printed"], "claim_mine": m["claim"],
                    "blind": m["blind"]["published"], "exact": term in EXACT})
        out.append(row)
    return out


def lead_table(mine, lead_rows):
    out = []
    for lr in lead_rows:
        term = lr["term"]
        if term not in mine:
            raise KeyError(f"no value of mine for {term}")
        m = mine[term]
        u_ref = float(lr["u"]) if lr.get("u") not in (None, "") else None
        row = compare(term, float(m["value"]), float(m["u"]), float(lr["value"]), u_ref, half_unit(lr["printed"]))
        row.update({"ref_source": f"lead, {lr['claim']}", "ref_printed": lr["printed"], "claim_mine": m["claim"],
                    "lead_claim": lr["claim"], "conversion": lr.get("conversion", "none"), "blind": m["blind"]["lead"],
                    "exact": term in EXACT})
        out.append(row)
    return out


def diagnostics(here=HERE, repo=REPO):
    """Like-for-like rows for the two readings where my claimed value and the lead's differ by choice (H8, H9 with or
    without pi, P-094 and 7a; the sign of E_iii's cross term, P-103 and 7b). Outside 8cj's verdicts: the same arithmetic,
    printed for information only. Run 35, written after the rows under the rule were seen."""
    out = os.path.join(here, "out")
    e7 = json.load(open(os.path.join(out, "e7_row.json")))["alternative_printed_c8_c9_not_a_value"]
    m6r = json.load(open(os.path.join(out, "m6r_row.json")))
    e23 = json.load(open(os.path.join(out, "eii_eiii.json")))["E_iii"]
    col = {r["term"]: r for r in json.load(open(os.path.join(out, "checker_column.json")))["rows"]}
    lead7 = json.load(open(os.path.join(repo, "helium", "w2", "e6_recoil_vii_23S.json")))
    s, m, x = (e23["parts"][k] for k in ("-5 E_C", "D_C (DX-1)", "X_C (XBC-2)"))
    rows = [
        ("E_vii row, H8 and H9 as printed", float(e7["row He(2³S) - He⁺(1s)"]), float(e7["u_row"]),
         "lead (P-094, e6_recoil_vii_23S.json 'values')", float(lead7["values"]["E_vii"]), float(lead7["u"]["E_vii"])),
        ("E_vii row, H8 and H9 as printed", float(e7["row He(2³S) - He⁺(1s)"]), float(e7["u_row"]),
         "PYP16 Table 3, printed -11.86715 (u none; h 5e-6)", -11.86715, 5e-6),
        ("E_vii row, H8 and H9 times pi (my claimed value)", col["E_vii row"]["value"], col["E_vii row"]["u"],
         "lead (P-094, 'with_pi_in_H8_H9_NOT_COMPARED'; u none stated, h 5e-11)",
         float(lead7["with_pi_in_H8_H9_NOT_COMPARED"]["E_vii"]), 5e-11),
        ("m alpha^6 recoil row, H8 and H9 as printed", float(m6r["alternative_printed_c8_c9_not_a_value"]["row He(2³S) - He⁺(1s)"]),
         float(m6r["alternative_printed_c8_c9_not_a_value"]["u"]), "lead (P-108: -11.718 969 5, u 5.1e-4)", -11.7189695, 5.1e-4),
        ("E_iii with its cross term X_C reversed (S + M - X)", s[0] + m[0] - x[0], s[1] + m[1] + x[1],
         "PYP16 Table 3, printed 0.02511 (u none; h 5e-6)", 0.02511, 5e-6),
    ]
    res = []
    for what, a, ua, src, b, ub in rows:
        d, U = a - b, ua + ub
        res.append({"what": what, "mine": a, "u_mine": ua, "other": b, "u_other": ub, "other_source": src, "d": d, "U": U,
                    "same_arithmetic": verdict(d, U)})
    return res


def _fmt(x, p=10):
    return "—" if x is None else f"{x:.{p}g}"


def markdown_diag(diag):
    lines = ["## Diagnostics, outside the rule: like-for-like readings (written after the rows above were seen)", "",
             "Not verdicts. The same arithmetic, for the two places where my claimed value and the lead's differ by a "
             "choice of reading: the factor π in PYP16's H₈ and H₉ (NOTES.md 7a; the lead's P-094) and the sign of E_iii's "
             "cross term (7b; the lead's P-103).", "",
             "| reading | mine (u) | other (u) | other source | d | U | same arithmetic |", "|---|---|---|---|---|---|---|"]
    for r in diag:
        lines.append(f"| {r['what']} | {_fmt(r['mine'], 12)} ({_fmt(r['u_mine'], 2)}) | {_fmt(r['other'], 12)} "
                     f"({_fmt(r['u_other'], 2)}) | {r['other_source']} | {_fmt(r['d'], 3)} | {_fmt(r['U'], 3)} | "
                     f"{r['same_arithmetic']} |")
    return "\n".join(lines) + "\n"


def markdown(pub, lead):
    lines = ["# R3c: per-term comparison (NOTES.md 8cj; made by `compare_r3c.py`)", "",
             "Rule: PREREGISTRATION.md section 2. U = u(mine) + u(ref); agree if |d| <= U, disagree if |d| > 3U (to be "
             "confirmed), in between otherwise. Where the reference states no u, u(ref) = 0 and the verdict with "
             "u(ref) = h (half a unit of its last printed digit) is also given. Mine are estimates except -E_Dirac and E_LG. "
             "The blindness column says what I had seen of the reference before computing my value (NOTES.md section 0).", ""]
    for title, rows in (("Against the published values", pub), ("Against the lead's claimed values (R3)", lead)):
        lines += [f"## {title}", ""]
        if not rows:
            lines += ["(none)", ""]
            continue
        lines += ["| term | mine (u) | reference (u; h) | source | d | U | verdict | verdict with h | my blindness |",
                  "|---|---|---|---|---|---|---|---|---|"]
        for r in rows:
            uref = _fmt(r["u_ref"], 3) if r["u_ref_stated"] else "none stated"
            lines.append(f"| {r['term']} | {_fmt(r['mine'], 12)} ({_fmt(r['u_mine'], 2)}) | {r['ref_printed']} ({uref}; "
                         f"h {_fmt(r['h'], 2)}) | {r['ref_source']} | {_fmt(r['d'], 3)} | {_fmt(r['U'], 3)} | "
                         f"{r['verdict']} | {r.get('verdict_with_h', '(u stated)')} | {r['blind']} |")
        lines.append("")
    return "\n".join(lines) + "\n"


def main():
    mine = my_rows()
    pub = published_table(mine, read_refs())
    lead_file = os.path.join(HERE, "out", "lead_values.json")
    lead = lead_table(mine, json.load(open(lead_file))["rows"]) if os.path.exists(lead_file) else []
    diag = diagnostics() if lead else []
    res = {"what": "R3c per-term comparison (NOTES.md 8cj); mine are estimates except -E_Dirac(He+) and E_LG",
           "published": pub, "lead": lead, "diagnostics_outside_the_rule": diag}
    with open(os.path.join(HERE, "out", "compare_r3c.json"), "w") as fh:
        json.dump(res, fh, indent=1, ensure_ascii=False)
    with open(os.path.join(HERE, "compare_r3c.md"), "w") as fh:
        fh.write(markdown(pub, lead) + ("\n" + markdown_diag(diag) if diag else ""))
    for r in diag:
        print(f"diag: {r['what'][:48]:<48} d={r['d']:+.3e} U={r['U']:.2e} {r['same_arithmetic']}")
    for r in pub + lead:
        print(f"{r['term']:<24} {r['ref_source'][:40]:<40} d={r['d']:+.3e} U={r['U']:.2e} {r['verdict']:<12} "
              f"h: {r.get('verdict_with_h', '-')}")


if __name__ == "__main__":
    main()
