"""R3c run 35: the lead's (R3's) values, for the comparison of NOTES.md 8cj, read by script.

Source: `helium/w2/compare_w2_output.txt`, the lead's committed table, which R3's closing claim P-109 says holds the values of
P-071 to P-108 ("Every number is read by `gate_summary.py` from the committed table `compare_w2_output.txt`"). Only rows in
the units of my column are taken (alpha^6 m, alpha^6 m^2/M, ln k0); the lead's MHz rows wait for the MHz rule (8cj (d)).
Each value is tied to the claim rows of CLAIMS.md that state it: the value rounded to 7 to 10 significant digits, written in
the ledger's style (digits after the point in groups of three, separated by spaces), must occur in a row that cites task R3;
the matched text is stored beside the value. No conversion is needed for these rows (same units and row convention as mine:
P06's layout for alpha^6 m; atom values for E_i to E_vi; He(2³S) minus He⁺(1s) for E_vii, as the lead's P-094 states).

Run from the repository root:  python helium/checks/r3c/lead_values.py   (-> out/lead_values.json)
"""
import json
import os
import re
from decimal import Decimal, ROUND_HALF_EVEN

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
TABLE = os.path.join(REPO, "helium", "w2", "compare_w2_output.txt")
LEDGER = os.path.join(REPO, "CLAIMS.md")

# lead's row name in compare_w2_output.txt -> my term (only rows in my units)
MAP = {
    "ln k0": "ln k0",
    "E_Q": "E_Q", "E'_A": "E'_A", "E_B": "E_B", "E_C": "E_C", "E_D": "E_D",
    "E^(6) subtotal": "m alpha^6 Subtotal", "E_R1": "E_R1", "E_R2": "E_R2", "E^(6) total": "m alpha^6 Total",
    "E_i of E^(6,1)": "E_i", "E_ii of E^(6,1)": "E_ii", "E_iii of E^(6,1)": "E_iii", "E_iv of E^(6,1)": "E_iv",
    "E_v of E^(6,1)": "E_v", "E_vi of E^(6,1)": "E_vi", "E_vii of E^(6,1)": "E_vii row",
}
R3_CLAIMS = ["P-071", "P-072"] + [f"P-{n:03d}" for n in range(77, 110)]


def parse_table(path=TABLE):
    """{lead row name: (value string, u string)} from the lead's fixed-width table."""
    rows = {}
    pat = re.compile(r"^(.+?)\s+([+-]?\d+\.\d+)\s+(\d+(?:\.\d+)?e[+-]?\d+)\s+\S+\s+\S+\s+[+-]\S+\s+\S+\s+(agree|in between|disagree)")
    for line in open(path):
        m = pat.match(line.rstrip("\n"))
        if m:
            name, val, u = m.group(1).strip(), m.group(2), m.group(3)
            if name in rows:
                raise ValueError(f"duplicate row {name}")
            rows[name] = (val, u)
    return rows


def grouped(val, sig):
    """The value rounded to sig significant digits in the ledger's style: '0.002 440 817', '17.189 815', '4.364 038 0'."""
    d = Decimal(val).copy_abs()
    q = Decimal(1).scaleb(d.adjusted() - sig + 1)
    s = str(d.quantize(q, rounding=ROUND_HALF_EVEN))
    if "." not in s:
        return s
    ip, fp = s.split(".")
    return ip + "." + " ".join(fp[i:i + 3] for i in range(0, len(fp), 3))


def claim_rows(path=LEDGER):
    out = {}
    for line in open(path):
        m = re.match(r"^\| (P-\d{3}) \|", line)
        if m:
            out[m.group(1)] = line
    return out


def _group_int(g):
    """'164775.354' -> '164 775.354' (the ledger also groups the integer digits of large numbers)."""
    ip, _, fp = g.partition(".")
    k = len(ip) % 3 or 3
    ip2 = " ".join([ip[:k]] + [ip[i:i + 3] for i in range(k, len(ip), 3)])
    return ip2 + ("." + fp if fp else "")


def tie(val, rows, ids=R3_CLAIMS, sigs=(10, 9, 8, 7, 6)):
    """Claims (of R3) whose text holds the value at 6 to 10 significant digits; returns [(claim, matched text)].
    (Run 35, after the comparisons of 8ck: 6 digits and grouped integer digits added for the MHz rows; a label only.)"""
    hits = []
    sign = "−" if val.strip().startswith("-") else ""
    for sig in sigs:
        g0 = grouped(val, sig)
        forms = [g0] if len(g0.partition(".")[0]) <= 3 else [g0, _group_int(g0)]
        for cid in ids:
            text = rows.get(cid, "")
            for cand in [x for g in forms for x in ([sign + g, "-" + g] if sign else [g])]:
                k = text.find(cand)
                if k >= 0 and (k + len(cand) >= len(text) or not text[k + len(cand)].isdigit()):
                    hits.append((cid, text[max(0, k - 60):k + len(cand) + 40]))
                    break
        if hits:
            return hits, sig
    return [], None


def lead_rows(table=TABLE, ledger=LEDGER):
    t = parse_table(table)
    rows = claim_rows(ledger)
    out = []
    for name, term in MAP.items():
        if name not in t:
            raise KeyError(f"lead row missing: {name}")
        val, u = t[name]
        hits, sig = tie(val, rows)
        out.append({"term": term, "lead_row": name, "value": val, "u": u, "printed": val,
                    "claim": ", ".join(sorted({h[0] for h in hits})) or "not found in R3's claims",
                    "tie_digits": sig, "quotes": [h[1] for h in hits], "conversion": "none (same units and convention)"})
    # the mα⁶ recoil row: the lead's table holds it in MHz only; P-108 states it in my units (He minus He⁺, α⁶m²/M)
    val, u = "-11.7189695", "5.1e-4"
    hits, sig = tie(val, rows, ids=["P-108"])
    if not hits:
        raise ValueError("P-108's recoil row not found in its text")
    out.append({"term": "m alpha^6 recoil row", "lead_row": "P-108's text (the table holds MHz only)", "value": val, "u": u,
                "printed": val, "claim": "P-108", "tie_digits": sig, "quotes": [h[1] for h in hits],
                "conversion": "none (P-108 states it in alpha^6 m^2/M, He(2³S) minus He⁺(1s))"})
    return out


def main():
    rows = lead_rows()
    with open(os.path.join(HERE, "out", "lead_values.json"), "w") as fh:
        json.dump({"what": "the lead's values (R3), from helium/w2/compare_w2_output.txt, tied to R3's claims (NOTES.md 8cj)",
                   "rows": rows}, fh, indent=1, ensure_ascii=False)
    for r in rows:
        print(f"{r['term']:<20} {r['value']:>24} u {r['u']:<8} {r['claim']:<18} digits {r['tie_digits']}")


if __name__ == "__main__":
    main()
