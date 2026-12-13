#!/usr/bin/env python3
"""S6 checker: blind re-transcription of the H-B input data.

Written for task S6 (checker) without opening helium/allorder-crosscheck/data/,
helium/allorder-crosscheck/lead/ or the lead's code. The list of tables comes from
helium/targets/SOURCES.md, section (c) (task S2):

  YPP22a  Yerokhin, Patkos & Pachucki, Phys. Rev. A 106, 022815 (2022), arXiv:2206.14161v1
          Table 1 (tab:sescr), Table 2 (tab:vpscr), Table 3 (tab:twoph),
          Table 4 (tab:coef:2ph:nonmix), Table 5 (tab:coef:nonmix), Table 6 (tab:ho:nonmix)
  YPP23   Yerokhin, Patkos & Pachucki, Phys. Rev. A 107, 012810 (2023), arXiv:2211.17062v1
          Table 2 (tab:ma7), and the constants quoted in its text (B_50, delta_1)

Whole tables are read, every row and every column, including the comparison rows
with earlier work and the states H-B does not use, so that nothing is selected by hand.

Method: the arXiv LaTeX source is parsed directly; no number is typed by hand.
  * LaTeX comments (unescaped %) are removed first, so commented-out columns are ignored.
  * The table body is the text between the header's "\\hline\\[-5pt]" and
    "\\end{tabular}"; rows are split on "\\\\" (a row may span source lines) and
    cells on "&".
  * \\multicolumn{n}{a}{X} is unwrapped to X, \\nicefrac{a}{b} becomes the exact
    rational a/b, thin spaces "\\," are removed.
  * "v(u)" means an uncertainty u in units of the last printed digit of v; it is
    converted exactly (Decimal) to the units of v. An empty cell is not a value.

Usage (run with python -I; the sources are untrusted data, passed as paths):
  python3 -I transcribe_hb_check.py --ypp22a PATH/helike_new6.tex \\
      --ypp23 PATH/helike_ma7_4.tex [--ypp22a-archive F] [--ypp23-archive F] [--out DIR]

Output: one CSV file per table plus one for quoted constants, in long format
(one printed number per line), and MANIFEST.csv with SHA-256 hashes of the inputs.
"""
import argparse
import csv
import hashlib
import re
import sys
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

FIELDS = ["source", "arxiv", "table", "label", "row", "variant", "column",
          "printed", "value", "uncertainty", "unit", "tex_line"]

NUM_RE = re.compile(r"^([+-]?)(\d+)(?:\.(\d+))?(?:\((\d+)(?:\.(\d+))?\))?$")


# ---------------------------------------------------------------- LaTeX helpers

def strip_comments(text):
    """Remove everything from an unescaped % to the end of its line."""
    out = []
    for line in text.split("\n"):
        m = re.search(r"(?<!\\)%", line)
        out.append(line[:m.start()] if m else line)
    return "\n".join(out)


def brace_group(s, i):
    """s[i] must be '{'; return (content, index after the matching '}')."""
    assert s[i] == "{", (s[i:i + 20])
    depth = 0
    for j in range(i, len(s)):
        if s[j] == "{":
            depth += 1
        elif s[j] == "}":
            depth -= 1
            if depth == 0:
                return s[i + 1:j], j + 1
    raise ValueError("unbalanced braces: " + s[i:i + 40])


def unwrap(cell):
    """Unwrap \\multicolumn{n}{a}{X}; return (span, X)."""
    c = cell.strip()
    if c.startswith("\\multicolumn"):
        i = len("\\multicolumn")
        span, i = brace_group(c, i)
        _align, i = brace_group(c, i)
        content, i = brace_group(c, i)
        rest = c[i:].strip()
        assert rest == "", ("text after multicolumn", cell)
        return int(span), content.strip()
    return 1, c


def split_top(s, sep):
    """Split s on sep, ignoring separators inside braces."""
    parts, depth, cur, i = [], 0, [], 0
    while i < len(s):
        ch = s[i]
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
        if depth == 0 and s.startswith(sep, i):
            parts.append("".join(cur))
            cur = []
            i += len(sep)
            continue
        cur.append(ch)
        i += 1
    parts.append("".join(cur))
    return parts


def split_rows(body):
    """Split a tabular body into rows on \\\\, dropping a leading [3pt]-type spacing."""
    rows = []
    for chunk in split_top(body, "\\\\"):
        chunk = re.sub(r"^\s*\[[^\]]*\]", "", chunk)
        if chunk.strip():
            rows.append(chunk)
    return rows


def norm_label(s):
    """Normalise a row or state label: drop $, thin spaces, spaces and {} groups that are empty."""
    s = s.replace("$", "").replace("\\,", "").replace("{}", "")
    s = re.sub(r"\s+", "", s)
    return s


def norm_variant(s):
    s = s.strip()
    m = re.fullmatch(r"(Refs?)\.~\\cite\{([^}]*)\}", s)
    if m:
        return f"{m.group(1)}. {m.group(2)}"
    return s


def parse_number(cell):
    """Return (value, uncertainty) as exact strings, or None for an empty cell."""
    c = cell.replace("\\,", "").replace("$", "")
    c = re.sub(r"\s+", "", c)
    if c == "":
        return None
    m = re.fullmatch(r"\\nicefrac\{(\d+)\}\{(\d+)\}", c)
    if m:
        f = Fraction(int(m.group(1)), int(m.group(2)))
        return f"{f.numerator}/{f.denominator}", ""
    m = NUM_RE.match(c)
    if not m:
        raise ValueError(f"cannot parse number: {cell!r}")
    sign, ip, fp, ui, uf = m.groups()
    value = f"{sign}{ip}" + (f".{fp}" if fp is not None else "")
    if ui is None:
        unc = ""
    elif uf is not None:          # "5.2(1.3)": uncertainty already in the units of the value
        unc = format(Decimal(f"{ui}.{uf}"), "f")
    else:                         # "2.41058(36)": in units of the last digit
        ndec = len(fp) if fp is not None else 0
        unc = format(Decimal(int(ui)).scaleb(-ndec), "f")
    return value, unc


# ------------------------------------------------------------- table extraction

def locate(raw, label):
    """Return (tabular text without comments, first line number of the body) for a table label."""
    key = "\\label{" + label + "}"
    assert raw.count(key) == 1, (label, raw.count(key))
    i = raw.index(key)
    b = raw.index("\\begin{tabular}", i)
    e = raw.index("\\end{tabular}", b)
    head_end = re.compile(r"\\hline\s*\\\\\s*\[-5pt\]").search(raw, b, e)
    assert head_end, label
    header = strip_comments(raw[b:head_end.start()])
    body_start = head_end.end()
    body_line = raw.count("\n", 0, body_start) + 1
    return header, raw[body_start:e], body_line


def header_columns(header):
    """Expand the header rows into one list of column names (multi-row headers joined by ' | ')."""
    i = header.index("\\begin{tabular}") + len("\\begin{tabular}")
    _spec, j = brace_group(header, i)          # the column spec has nested braces, e.g. w{3.8}
    header = header[j:]
    rows = []
    for r in split_rows(header):
        if re.fullmatch(r"\s*(\\cline\{[^}]*\}\s*)+", r):
            continue
        cols = []
        for cell in split_top(r, "&"):
            span, content = unwrap(cell)
            cols.extend([norm_label(content)] * span)
        rows.append(cols)
    if len(rows) == 1:
        return rows[0]
    width = max(len(r) for r in rows)
    padded = [r + [""] * (width - len(r)) for r in rows]
    return [" | ".join(x for x in col if x) for col in zip(*padded)]


def body_rows_with_lines(raw_body, first_line):
    """Rows of the body, each with the source line where it starts.

    Comments are removed first (line structure kept), so a commented-out "\\\\" cannot split a row.
    """
    text = strip_comments(raw_body)
    rows = []
    line = first_line
    for chunk in split_top(text, "\\\\"):
        m = re.match(r"^\s*\[[^\]]*\]", chunk)
        content = chunk[m.end():] if m else chunk
        if content.strip():
            offset = len(chunk) - len(content) + (len(content) - len(content.lstrip()))
            rows.append((content, line + chunk[:offset].count("\n")))
        line += chunk.count("\n")
    return rows


def record(src, arxiv, table, label, row, variant, column, printed, parsed, unit, tex_line):
    value, unc = parsed
    return {"source": src, "arxiv": arxiv, "table": table, "label": label, "row": row,
            "variant": variant, "column": column, "printed": printed.strip(),
            "value": value, "uncertainty": unc, "unit": unit, "tex_line": tex_line}


def z_tables(raw, label, table, unit):
    """YPP22a Tables 1-3: rows by Z (continuation rows inherit Z), 8 state columns, optional label."""
    header, body, line0 = locate(raw, label)
    cols = header_columns(header)
    expected = ["Z", "(1s1s)_0", "(1s2s)_0", "(1s2s)_1", "(1s2p_{1/2})_0", "(1s2p_{1/2})_1",
                "(1s2p_{3/2})_1", "(1s2p_{3/2})_2", "offdiag", ""]
    assert cols == expected, (label, cols)
    out, z = [], None
    for text, ln in body_rows_with_lines(body, line0):
        cells = split_top(text, "&")
        assert 9 <= len(cells) <= 10, (label, ln, cells)
        zc = cells[0].strip()
        if zc:
            z = str(int(zc))
        variant = norm_variant(cells[9]) if len(cells) == 10 and cells[9].strip() else "this work"
        for col, cell in zip(cols[1:9], cells[1:9]):
            _span, content = unwrap(cell)
            p = parse_number(content)
            if p is not None:
                out.append(record("YPP22a", "2206.14161v1", table, label, z, variant, col,
                                  cell, p, unit, ln))
    return out


def state_tables(raw, label, table, unit, expected_cols):
    """YPP22a Tables 4-5: rows by state."""
    header, body, line0 = locate(raw, label)
    cols = header_columns(header)
    assert cols == expected_cols, (label, cols)
    out = []
    for text, ln in body_rows_with_lines(body, line0):
        cells = split_top(text, "&")
        state = norm_label(cells[0])
        assert len(cells) <= len(cols), (label, ln, cells)
        for col, cell in zip(cols[1:], cells[1:]):
            _span, content = unwrap(cell)
            p = parse_number(content)
            if p is not None:
                out.append(record("YPP22a", "2206.14161v1", table, label, state, "", col,
                                  cell, p, unit, ln))
    return out


def ho_table(raw):
    """YPP22a Table 6 (tab:ho:nonmix): state header rows, then rows by Z."""
    label = "tab:ho:nonmix"
    header, body, line0 = locate(raw, label)
    cols = header_columns(header)
    assert cols == ["Z", "1/Z^0", "1/Z^1", "1/Z^{2+}", "FNS", "Total"], cols
    out, state = [], None
    for text, ln in body_rows_with_lines(body, line0):
        cells = split_top(text, "&")
        if len(cells) == 1:
            span, content = unwrap(cells[0])
            state = norm_label(content)
            continue
        assert len(cells) == 6 and state, (ln, cells)
        z = str(int(cells[0].strip()))
        for col, cell in zip(cols[1:], cells[1:]):
            p = parse_number(cell)
            assert p is not None, (ln, cell)
            out.append(record("YPP22a", "2206.14161v1", 6, label, f"{state} Z={z}", "", col,
                              cell, p, "m alpha^2 (Z alpha)^5", ln))
    return out


def ypp23_table2(raw):
    label = "tab:ma7"
    header, body, line0 = locate(raw, label)
    cols = header_columns(header)
    expected = ["Z",
                "2^3S | E^{(7,2)}/Z^6", "2^3S | E^{(7,1)}/Z^6", "2^3S | E^{(7,0)}/Z^6",
                "2^3P | E^{(7,2)}/Z^6",
                "2^3P_0 | E^{(7,1)}/Z^6", "2^3P_0 | E^{(7,0)}/Z^6",
                "2^3P_2 | E^{(7,1)}/Z^6", "2^3P_2 | E^{(7,0)}/Z^6"]
    assert cols == expected, cols
    out = []
    for text, ln in body_rows_with_lines(body, line0):
        cells = split_top(text, "&")
        if len(cells) == 1:     # "1/Z-expansion coefficients" sub-heading
            continue
        row = norm_label(cells[0])
        if re.fullmatch(r"\d+", row):
            row = f"Z={int(row)}"
        assert len(cells) <= len(cols), (ln, cells)
        for col, cell in zip(cols[1:], cells[1:]):
            p = parse_number(unwrap(cell)[1])
            if p is not None:
                out.append(record("YPP23", "2211.17062v1", 2, label, row, "", col, cell, p,
                                  "m alpha^7 (E^(7,i) of YPP23 eq:18, divided by Z^6)", ln))
    return out


def quoted_constants(raw23, raw22):
    """Numbers quoted in the running text (regex on the raw source; each must match exactly once).

    kind "dec": one group, a printed decimal; kind "frac": groups (sign, numerator, denominator).
    The first six are the constants SOURCES.md (c) names or that eq4b/eq6 of YPP22a use; the
    E^(8) numbers of YPP23 Sec. "Higher-order effects" are outside (c) and transcribed for completeness.
    """
    DEC = r"(-?[\d.\\, ]+?)"
    specs = [
        ("YPP23", raw23, "B_50 (first printing)", r"B_\{50\}\s*=\s*" + DEC + r"\s*\$ and \$C_\{40\}", "dec",
         "text after eq:4 (notations), Sec. on the alpha^7 formulas; cites yerokhin:18:hydr"),
        ("YPP23", raw23, "C_40", r"C_\{40\}\s*=\s*" + DEC + r"\s*\$ are the hydrogenic", "dec",
         "text after eq:4 (notations); three-loop (Z alpha)^4 coefficient; cites yerokhin:18:hydr"),
        ("YPP23", raw23, "B_50", r"where \$B_\{50\}\s*=\s*" + DEC + r"\s*\$, see Ref", "dec",
         "text after the unlabelled eq. for c_1^(7,0)(2loop), Sec. Numerical results; cites yerokhin:22:helike (YPP22a)"),
        ("YPP23", raw23, "delta_1(2^3S)", r"\\delta_\{1\}\(2\{\}\^3S\)\s*=\s*" + DEC + r"\s*\$", "dec",
         "text after the unlabelled eq. for c_1^(8,1); cites drake:88:cjp (D88)"),
        ("YPP23", raw23, "delta_1(2^3P)", r"\\delta_\{1\}\(2\{\}\^3P\)\s*=\s*" + DEC + r"\s*\$", "dec",
         "text after the unlabelled eq. for c_1^(8,1); cites drake:88:cjp (D88)"),
        ("YPP23", raw23, "c_1^(8,1)/delta_1, rational part",
         r"c\^\{\(8,1\)\}_1\s*=\s*\\Big\(()\\frac\{(\d+)\}\{(\d+)\}\s*-\s*\\ln 2\\Big\)", "frac",
         "unlabelled eq. c_1^(8,1) = (427/192 - ln 2) delta_1"),
        ("YPP22a", raw22, "a_81/c_1, rational part", r"a_\{81\}\s*=\s*\(()(\d+)/(\d+)\s*-\s*\\ln 2\)", "frac",
         "text after eq7: a_81 = (427/192 - ln 2) c_1"),
        ("YPP22a", raw22, "A_62(ns)", r"A_\{62\}\(ns\)\s*=\s*(-?\d+)", "dec",
         "text before eq6 (hydrogenic self-energy coefficient giving a_72 = -c_1/pi)"),
        # outside SOURCES.md (c): YPP23 Sec. Higher-order effects
        ("YPP23", raw23, "E_D^(8)(2s)=E_D^(8)(2p_1/2), coefficient of Z^8",
         r"E\^\{\(8\)\}_D\(2s\)\s*=\s*E\^\{\(8\)\}_D\(2p_\{1/2\}\)\s*=\s*(-?)\\frac\{(\d+)\}\{(\d+)\}", "frac",
         "Sec. Higher-order effects (outside SOURCES.md (c))"),
        ("YPP23", raw23, "E_D^(8)(2p_3/2), coefficient of Z^8",
         r"E\^\{\(8\)\}_D\(2p_\{3/2\}\)\s*=\s*(-?)\\frac\{(\d+)\}\{(\d+)\}", "frac",
         "Sec. Higher-order effects (outside SOURCES.md (c))"),
        ("YPP23", raw23, "E_1ph^(8)(2^3S), coefficient of Z^7",
         r"E\^\{\(8\)\}_\{\\rm 1ph\}\\left\(2\^3S\\right\)\s*=\s*&\\\s*" + DEC + r"\\,Z\^7", "dec",
         "Sec. Higher-order effects, cites mohr:85:pra (outside SOURCES.md (c))"),
        ("YPP23", raw23, "E_1ph^(8)(2^3P_0), coefficient of Z^7",
         r"E\^\{\(8\)\}_\{\\rm 1ph\}\\left\(2\^3P_0\\right\)\s*=\s*&\\\s*" + DEC + r"\\,Z\^7", "dec",
         "Sec. Higher-order effects, cites mohr:85:pra (outside SOURCES.md (c))"),
        ("YPP23", raw23, "E_1ph^(8)(2^3P_2), coefficient of Z^7",
         r"E\^\{\(8\)\}_\{\\rm 1ph\}\\left\(2\^3P_2\\right\)\s*=\s*&\\\s*" + DEC + r"\\,Z\^7", "dec",
         "Sec. Higher-order effects, cites mohr:85:pra (outside SOURCES.md (c))"),
    ]
    out = []
    for src, raw, name, rx, kind, where in specs:
        hits = list(re.finditer(rx, raw))
        assert len(hits) == 1, (name, len(hits))
        m = hits[0]
        ln = raw.count("\n", 0, m.start()) + 1
        if kind == "frac":
            sign, num, den = m.groups()
            f = Fraction(int(num), int(den)) * (-1 if sign == "-" else 1)
            parsed = (f"{f.numerator}/{f.denominator}", "")
            printed = m.group(0)
        else:
            parsed = parse_number(m.group(1))
            printed = m.group(1)
        arx = "2211.17062v1" if src == "YPP23" else "2206.14161v1"
        out.append(record(src, arx, "text", where, name, "", "value", printed, parsed,
                          "dimensionless", ln))
    return out


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--ypp22a", required=True, help="YPP22a LaTeX source (helike_new6.tex)")
    ap.add_argument("--ypp23", required=True, help="YPP23 LaTeX source (helike_ma7_4.tex)")
    ap.add_argument("--ypp22a-archive", help="arXiv e-print archive of 2206.14161v1, for its hash")
    ap.add_argument("--ypp23-archive", help="arXiv e-print archive of 2211.17062v1, for its hash")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent))
    a = ap.parse_args(argv)

    raw22 = Path(a.ypp22a).read_text(encoding="utf-8")
    raw23 = Path(a.ypp23).read_text(encoding="utf-8")
    out = Path(a.out)

    files = {
        "YPP22a_table1_sescr.csv": z_tables(raw22, "tab:sescr", 1, "alpha^2 (Z alpha)^3"),
        "YPP22a_table2_vpscr.csv": z_tables(raw22, "tab:vpscr", 2, "alpha^2 (Z alpha)^3"),
        "YPP22a_table3_twoph.csv": z_tables(raw22, "tab:twoph", 3, "eV"),
        "YPP22a_table4_coef_2ph.csv": state_tables(raw22, "tab:coef:2ph:nonmix", 4, "dimensionless",
                                                   ["", "a_{20}", "a_{40}"]),
        "YPP22a_table5_coef.csv": state_tables(raw22, "tab:coef:nonmix", 5, "dimensionless",
                                               ["", "a_{51}", "a_{50}", "a_{61}", "a_{60}", "a_{72}", "a_{71}"]),
        "YPP22a_table6_ho_nonmix.csv": ho_table(raw22),
        "YPP23_table2_ma7.csv": ypp23_table2(raw23),
        "quoted_constants_check.csv": quoted_constants(raw23, raw22),
    }
    total = 0
    for name, recs in files.items():
        keys = [(r["label"], r["row"], r["variant"], r["column"]) for r in recs]
        assert len(keys) == len(set(keys)), name
        with open(out / name, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=FIELDS, lineterminator="\n")
            w.writeheader()
            w.writerows(recs)
        print(f"{name}: {len(recs)} values")
        total += len(recs)
    print(f"total: {total} values")

    with open(out / "MANIFEST.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["input", "arxiv", "file", "sha256"])
        w.writerow(["YPP22a LaTeX", "2206.14161v1", Path(a.ypp22a).name, sha256(a.ypp22a)])
        w.writerow(["YPP23 LaTeX", "2211.17062v1", Path(a.ypp23).name, sha256(a.ypp23)])
        if a.ypp22a_archive:
            w.writerow(["YPP22a e-print archive", "2206.14161v1", "e-print", sha256(a.ypp22a_archive)])
        if a.ypp23_archive:
            w.writerow(["YPP23 e-print archive", "2211.17062v1", "e-print", sha256(a.ypp23_archive)])
    return 0


if __name__ == "__main__":
    sys.exit(main())
