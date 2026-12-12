"""Compare the lead (S3) and checker (S4) transcriptions of the comparison targets.

    python helium/targets/compare_transcriptions.py

Matches each lead value to the checker value at the same source, table and cell
(row and column), then requires exact agreement of the table number, the value
(as an exact decimal) and the uncertainty (as an exact decimal, or both absent).
Exit code 0 only if every lead value in scope is matched and agrees.

Values only the checker transcribed (it read whole tables) are counted and listed
in the report as "checker only"; they are not differences.
Out of scope for S4: C25 (claim T-001, not part of S2 (a) or (b)), and P06, which the
lead added later in task S3b and which needs its own blind checker task.
"""
from __future__ import annotations

import json
import re
import sys
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAD = HERE / "reference_values.yaml"
CHECK = HERE / "reference_values_check.yaml"
OUT_OF_SCOPE = {"C25", "P06"}


def read_lead(path: Path):
    """Minimal reader for the lead file: a list of flat records of double-quoted strings."""
    recs, cur = [], None
    for line in path.read_text().splitlines():
        m = re.match(r"^  - (\w+): (.*)$", line)
        if m:
            cur = {}
            recs.append(cur)
        else:
            m = re.match(r"^    (\w+): (.*)$", line)
            if not m:
                continue
        key, raw = m.groups()
        cur[key] = json.loads(raw) if raw.startswith('"') else raw
    return recs


def norm(s: str) -> str:
    s = re.sub(r"\\cite\{[^}]*\}", "", s)
    return re.sub(r"\s+", "", s.replace("\\,", "").replace("$", ""))


def lead_key(r):
    """(source, label, row, column) in the checker's key convention."""
    loc = r["location"]
    m = re.match(r"Table (\d+) \(([^)]+)\), row '(.*)'(?: in the (\S+) block)?, column '(.*)'$", loc)
    if not m:
        raise ValueError(f"unparsed location: {loc}")
    num, lab, row, block, col = m.groups()
    src = r["key"]
    if lab == "oprsQ1":
        q = re.match(r"\$Q_\{?(\w+?)\}?\s*\$", row).group(1)
        return src, int(num), lab, f"Q{q}", col
    if lab in ("tab:5", "tab:energy"):
        return src, int(num), lab, f"{block} {norm(row)}", col
    if lab in ("tab:S", "tab:P"):
        st = "2^3S" if lab == "tab:S" else "2^3P"
        return src, int(num), lab, f"{st} Z={row}", col
    if lab == "tb:results":
        s = re.match(r"n\^(\d)([SPDF])", col)
        return src, int(num), lab, f"{row}^{s.group(1)}{s.group(2)} (this work)", "ln k0"
    if lab.startswith("tab:sec:"):
        inter = re.search(r"\$\^(\d)\\!([SPDF])(\^[eo])?\$\s*$", row)
        return src, int(num), lab, ("SEC", norm(row.rsplit("$ $", 1)[0]), inter.group(0)), col
    return src, int(num), lab, norm(row), col


def check_key(e):
    lab, row = e["label"], e["row"]
    if lab == "oprsQ1":
        q = re.match(r"\$Q_\{?(\w+?)\}?\s*\$", row).group(1)
        return e["source"], e["table"], lab, f"Q{q}", e["column"]
    if lab in ("tab:5", "tab:energy"):
        st, rest = row.split(" ", 1)
        return e["source"], e["table"], lab, f"{st} {norm(rest)}", e["column"]
    if lab in ("tab:S", "tab:P", "tb:results"):
        return e["source"], e["table"], lab, row, e["column"]
    return e["source"], e["table"], lab, norm(row), e["column"]


def dec(s):
    if s in (None, ""):
        return None
    return Decimal(s.replace("e", "E"))


def main() -> int:
    lead = read_lead(LEAD)
    check = json.loads(CHECK.read_text())["entries"]
    cmap = {check_key(e): e for e in check}
    assert len(cmap) == len(check), "duplicate checker keys"

    # Second-order tables: the checker keys rows by position; the lead by formula.
    # Map the lead's distinct rows, in file order, to positions 1, 2, ... and
    # require the intermediate-state label to agree as well.
    sec_rows: dict = {}
    for r in lead:
        if r["key"] in OUT_OF_SCOPE:
            continue
        k = lead_key(r)
        if isinstance(k[3], tuple):
            sec_rows.setdefault(k[2], [])
            if k[3] not in sec_rows[k[2]]:
                sec_rows[k[2]].append(k[3])

    diffs, matched, skipped = [], set(), 0
    for r in lead:
        if r["key"] in OUT_OF_SCOPE:
            skipped += 1
            continue
        k = lead_key(r)
        if isinstance(k[3], tuple):
            pos = sec_rows[k[2]].index(k[3]) + 1
            inter = k[3][2]
            cand = [ck for ck in cmap if ck[2] == k[2] and ck[3].startswith(f"row{pos},")]
            if len(cand) != 1 or norm(inter) not in cand[0][3]:
                diffs.append((r["location"], "no matching checker row", r["value"], None))
                continue
            k = cand[0]
        e = cmap.get(k)
        if e is None:
            diffs.append((r["location"], "missing in checker file", r["value"], None))
            continue
        matched.add(k)
        if dec(r["value"]) != dec(e["value"]):
            diffs.append((r["location"], "value", r["value"], e["value"]))
        if dec(r.get("uncertainty")) != dec(e["uncertainty"]):
            diffs.append((r["location"], "uncertainty", r.get("uncertainty"), e["uncertainty"]))

    only_check = [k for k in cmap if k not in matched]
    in_scope = len(lead) - skipped
    print(f"lead values in scope: {in_scope} (skipped as out of scope: {skipped})")
    print(f"matched and compared: {len(matched)}")
    print(f"checker-only values (not in the lead file): {len(only_check)}")
    by_table: dict = {}
    for k in only_check:
        by_table[(k[0], k[1], k[2])] = by_table.get((k[0], k[1], k[2]), 0) + 1
    for t, n in sorted(by_table.items()):
        print(f"  {t[0]} Table {t[1]} ({t[2]}): {n}")
    print(f"differences: {len(diffs)}")
    for d in diffs:
        print("  DIFF", *d, sep=" | ")
    return 1 if diffs else 0


if __name__ == "__main__":
    sys.exit(main())
