#!/usr/bin/env python3
"""S6 checker: confirm the checker's LaTeX transcription against the arXiv PDFs.

A second reading path for the checker's own files (it uses no lead file): the PDFs of
arXiv:2206.14161v1 (YPP22a) and arXiv:2211.17062v1 (YPP23) are converted with
`pdftotext -layout`, which renders each table row on one text line. Then

  (1) every transcribed decimal value, with its printed uncertainty digits, must occur
      in the PDF text as a whole number token, and
  (2) for every table row (same table, row and variant), the row's values must occur in
      column order on a single line of the PDF text, so a shifted column is caught.

Exact rationals printed with \\nicefrac or \\frac (stacked in the PDF) are reported as not
checkable this way.

Usage: python3 -I check_hb_pdf.py --ypp22a-txt F --ypp23-txt F [--check-dir DIR]
"""
import argparse
import csv
import re
import sys
from pathlib import Path


def normalise_pdf_text(text):
    text = text.replace("−", "-").replace("–", "-")
    # join digit groups separated by one (thin) space, and a digit group with its "(u)"
    text = re.sub(r"(?<=\d) (?=\d)", "", text)
    text = re.sub(r"(?<=\d) \((?=\d)", "(", text)
    return text


def token(rec):
    p = rec["printed"]
    m = re.fullmatch(r"\s*\\multicolumn\{\d+\}\{[lcr]\}\{(.*)\}\s*", p)
    if m:
        p = m.group(1)
    p = re.sub(r"\s+", "", p.replace("\\,", "").replace("$", ""))
    if "frac" in p or "/" in rec["value"]:
        return None
    return p


def find_in_order(line, toks):
    pos = 0
    for t in toks:
        m = re.compile(r"(?<![\d.(])" + re.escape(t) + r"(?![\d)])").search(line, pos)
        if not m:
            return False
        pos = m.end()
    return True


def split_pair(lines, toks):
    """Fallback for a row that pdftotext splits over two adjacent lines (for example when an
    equation is typeset beside the table): every value must occur once in the two lines, and
    their horizontal positions must increase in column order. Returns the first line index."""
    for n in range(len(lines) - 1):
        pos = []
        for t in toks:
            rx = re.compile(r"(?<![\d.(])" + re.escape(t) + r"(?![\d)])")
            hits = [m.start() for ln in (lines[n], lines[n + 1]) for m in rx.finditer(ln)]
            if len(hits) != 1:
                break
            pos.append(hits[0])
        else:
            if pos == sorted(pos) and len(set(pos)) == len(pos):
                return n
    return None


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--ypp22a-txt", required=True)
    ap.add_argument("--ypp23-txt", required=True)
    ap.add_argument("--check-dir", default=str(Path(__file__).resolve().parent))
    a = ap.parse_args(argv)
    texts = {"YPP22a": normalise_pdf_text(Path(a.ypp22a_txt).read_text(encoding="utf-8")),
             "YPP23": normalise_pdf_text(Path(a.ypp23_txt).read_text(encoding="utf-8"))}
    lines = {k: v.split("\n") for k, v in texts.items()}

    recs = []
    for f in sorted(Path(a.check_dir).glob("*.csv")):
        if f.name == "MANIFEST.csv":
            continue
        with open(f, newline="", encoding="utf-8") as fh:
            recs.extend(csv.DictReader(fh))

    missing, skipped, found = [], [], 0
    for r in recs:
        t = token(r)
        if t is None:
            skipped.append(r)
            continue
        rx = re.compile(r"(?<![\d.(])" + re.escape(t) + r"(?![\d)])")
        if rx.search(texts[r["source"]]):
            found += 1
        else:
            missing.append((r, t))

    groups = {}
    for r in recs:
        if r["table"] == "text":
            continue
        groups.setdefault((r["source"], r["label"], r["row"], r["variant"]), []).append(r)
    bad_rows, good_rows, split_rows = [], 0, []
    for key, rs in groups.items():
        toks = [t for t in (token(r) for r in rs) if t is not None]
        # Table 6 and YPP23 Table 2 rows start with Z or c_i; the values alone must be in order
        if any(find_in_order(line, toks) for line in lines[key[0]]):
            good_rows += 1
        elif split_pair(lines[key[0]], toks) is not None:
            split_rows.append((key, split_pair(lines[key[0]], toks)))
            good_rows += 1
        else:
            bad_rows.append((key, toks))

    print(f"values found in PDF text: {found}; not checkable (stacked fractions): {len(skipped)}; "
          f"missing: {len(missing)}")
    for r, t in missing:
        print(f"  MISSING {r['source']} {r['label']} {r['row']} {r['variant']} {r['column']}: {t}")
    for r in skipped:
        print(f"  not checkable: {r['source']} {r['label']} {r['row']} {r['column']} = {r['value']}")
    print(f"table rows found in column order: {good_rows} of {len(groups)} "
          f"({len(split_rows)} of them split by the PDF layout over two adjacent lines)")
    for key, n in split_rows:
        print(f"  row split over PDF text lines {n + 1}-{n + 2}, values in column order: {key}")
    for key, toks in bad_rows:
        print(f"  ROW NOT FOUND {key}: {toks}")
    return 0 if not missing and not bad_rows else 1


if __name__ == "__main__":
    sys.exit(main())
