"""S4 blind re-transcription (checker) of the S2 (a) and (b) comparison targets.

Written without opening helium/targets/reference_values.yaml, helium/targets/lead/
or the S3 task notes. Table list taken from helium/targets/SOURCES.md only.

Usage:
    python -I helium/targets/check/transcribe_check.py <source_dir> [out.yaml]

<source_dir> holds one sub-directory per arXiv ID (with version), each containing
the unpacked e-print, e.g. <source_dir>/2103.01037v2/main.tex. Fetch them with
    curl -L -o src https://arxiv.org/e-print/<id> ; then gunzip / untar.

Each value is kept as printed (thin spaces and dcolumn markers removed), with the
uncertainty digits in parentheses converted to an absolute uncertainty in the same
units, as an exact decimal string. Nothing is rounded or retyped by hand.
"""
from __future__ import annotations

import re
import sys
from decimal import Decimal
from pathlib import Path

import json

# ---------------------------------------------------------------- LaTeX helpers


def strip_comments(tex: str) -> str:
    out = []
    for line in tex.splitlines():
        m = re.search(r"(?<!\\)%", line)
        out.append(line[: m.start()] if m else line)
    return "\n".join(out)


def table_envs(tex: str):
    """Yield (printed_number, label, body) for each uncommented table/table* env."""
    tex = strip_comments(tex)
    envs = list(re.finditer(r"\\begin\{(table\*?)\}(.*?)\\end\{\1\}", tex, re.S))
    for i, m in enumerate(envs, start=1):
        lab = re.search(r"\\label\{([^}]*)\}", m.group(2))
        yield i, (lab.group(1) if lab else None), m.group(2)


def get_table(tex: str, label: str):
    for num, lab, body in table_envs(tex):
        if lab == label:
            i = body.index("\\begin{tabular}") + len("\\begin{tabular}")
            depth = 0
            while True:  # skip the balanced column-spec group
                ch = body[i]
                depth += ch == "{"
                depth -= ch == "}"
                i += 1
                if depth == 0:
                    break
            return num, body[i: body.index("\\end{tabular}")]
    raise KeyError(label)


def rows(tab: str):
    """Split a tabular body into rows of cells (raw strings)."""
    tab = tab.replace("\\hline", "")
    parts = re.split(r"\\\\(?:\s*\[[^\]]*\])?", tab)
    out = []
    for p in parts:
        p = p.strip()
        if not p:
            continue
        out.append([c.strip() for c in p.split("&")])
    return out


NUM_RE = re.compile(r"^([+-]?)(\d*)(?:\.(\d*))?(?:\((\d+(?:\.\d*)?)\))?(?:\[([+-]\d+)\])?$")


def clean_num(cell: str):
    """Return (value_str, unc_str or None) or None if the cell holds no number."""
    s = cell
    s = re.sub(r"\$\^\{?[a-z]\}?\$", "", s)  # footnote marks $^a$
    s = s.replace("$-$", "-").replace("\u2212", "-")
    s = re.sub(r"\\vrule[^\n]*?0pt", "", s)
    for t in ("\\,", "$", "{", "}", "~", " ", "\t", "\n"):
        s = s.replace(t, "")
    s = s.replace("x", "")  # dcolumn alignment marker used by these authors
    if not s:
        return None
    m = NUM_RE.match(s)
    if not m or (not m.group(2) and not m.group(3)):
        return None
    sign, ip, fp, unc, exp = m.groups()
    ip = ip or "0"
    if fp is None and s.split("(")[0].endswith("."):
        fp = ""
    val = sign + ip + ("." + fp if fp is not None else "")
    nfrac = len(fp) if fp else 0
    u = None
    if unc is not None:
        if "." in unc:  # e.g. -5.2(1.3): uncertainty printed in the value's units
            u = Decimal(unc)
        else:
            u = Decimal(unc).scaleb(-nfrac)
    if exp is not None:
        val = format(Decimal(val).scaleb(int(exp)), "f") if False else val + "e" + exp
        if u is not None:
            u = u.scaleb(int(exp))
    return val, (format(u, "f") if u is not None else None)


def label_text(cell: str) -> str:
    s = cell.replace("\\,", " ").replace("\n", " ")
    s = re.sub(r"\s+", " ", s).strip()
    return s


# ---------------------------------------------------------------- per-table readers

ENTRIES = []


def add(src, arxiv, num, label, row, col, cell, unit, method, note=None):
    parsed = clean_num(cell)
    if parsed is None:
        return
    val, unc = parsed
    e = {
        "source": src,
        "arxiv": arxiv,
        "table": num,
        "label": label,
        "row": row,
        "column": col,
        "printed": label_text(cell),
        "value": val,
        "uncertainty": unc,
        "unit": unit,
        "method": method,
    }
    if note:
        e["note"] = note
    ENTRIES.append(e)


def simple(src, arxiv, tex, label, cols, unit, method, skip_header=1, rowkey=None,
           first_data_col=1):
    num, tab = get_table(tex, label)
    for r in rows(tab)[skip_header:]:
        key = label_text(r[0]) if rowkey is None else rowkey(r)
        for j, col in enumerate(cols):
            k = first_data_col + j
            if k < len(r):
                add(src, arxiv, num, label, key, col, r[k], unit, method)
    return num


def pyp21(d: Path):
    a, src = "2103.01037v2", "PYP21"
    tex = (d / a / "main.tex").read_text()
    m_calc = "calculation (variational wavefunctions); uncertainty as printed, numerical"
    simple(src, a, tex, "tab:1", ["2^3S", "2^3P"], "alpha^7 m", m_calc)
    # second-order tables: rows keyed by index and intermediate state
    for lab, col in (("tab:sec:2S1", "2^3S"), ("tab:sec:2P1", "2^3P")):
        num, tab = get_table(tex, lab)
        data = [r for r in rows(tab) if len(r) >= 3 and clean_num(r[2])]
        for i, r in enumerate(data, start=1):
            key = f"row {i}, intermediate {label_text(r[1])}"
            add(src, a, num, lab, key, col, r[2], "atomic units (m alpha^2 based; as printed)", m_calc)
    num, tab = get_table(tex, "oprsQ1")
    for r in rows(tab)[1:]:
        add(src, a, num, "oprsQ1", label_text(r[0]), "2^3S", r[2], "atomic units", m_calc)
        add(src, a, num, "oprsQ1", label_text(r[0]), "2^3P", r[3], "atomic units", m_calc)
    num, tab = get_table(tex, "tab:ma7")
    for r in rows(tab)[1:]:
        key = label_text(r[0])
        unit = "MHz" if "MHz" in key else "alpha^7 m"
        for j, col in enumerate(["2^3S", "2^3P", "He+(1S)"], start=1):
            if j < len(r):
                add(src, a, num, "tab:ma7", key, col, r[j], unit, m_calc)
    energy_breakdown(src, a, tex, "tab:5", ["2^3S", "2^3P"])


def energy_breakdown(src, a, tex, label, states=None):
    num, tab = get_table(tex, label)
    cols = ["(m/M)^0", "(m/M)^1", "(m/M)^2", "(m/M)^3", "Sum"]
    state = None
    for r in rows(tab)[1:]:
        m = re.match(r"\$\{\s*(\d)\^(\d)([SP]):\}\$", r[0].strip())
        if m:
            state = f"{m.group(1)}^{m.group(2)}{m.group(3)}"
            continue
        if states and state not in states:
            continue
        key = f"{state} {label_text(r[0]).replace('$', '')}"
        key = re.sub(r"\s*\\cite\{[^}]*\}", "", key)
        for j, col in enumerate(cols, start=1):
            if j < len(r):
                add(src, a, num, label, key, col, r[j], "MHz",
                    "theory sum; uncertainty as printed (estimate of uncalculated terms or input constants)")


def ppy17(d: Path):
    a = "1704.06902v4"
    energy_breakdown("PPY17", a, (d / a / "helsum.tex").read_text(), "tab:energy")


def ypp18(d: Path):
    a = "1808.00806v3"
    simple("YPP18", a, (d / a / "main.tex").read_text(), "tab:1", ["2^3S", "2^3P"],
           "atomic units", "calculation; uncertainty numerical, as printed")


def ypp22b(d: Path):
    a = "2207.04722v1"
    tex = (d / a / "bethelog_helike3.tex").read_text()
    for lab, state in (("tab:S", "2^3S"), ("tab:P", "2^3P")):
        num, tab = get_table(tex, lab)
        lastz = None
        for r in rows(tab)[1:]:
            z = label_text(r[0]).replace("$", "").replace("\\infty", "inf")
            ref = None
            if len(r) > 5 and r[5].strip():
                ref = re.sub(r"\\cite\{([^}]*)\}", r"\1", r[5].strip())
            if z:
                lastz = z
            key = f"Z={lastz}" + (f" ref {ref}" if ref else "")
            for j, col in enumerate(["beta_L1", "beta_L2", "beta_L3", "beta_L"], start=1):
                if j < len(r):
                    add("YPP22b", a, num, lab, f"{state} {key}", col, r[j],
                        "dimensionless (beta)", "calculation; uncertainty numerical, as printed")


def k19(d: Path):
    a = "1905.08248v2"
    tex = (d / a / "main.tex").read_text()
    num, tab = get_table(tex, "tb:results")
    header = None
    n = None
    sub = 0
    for r in rows(tab):
        cells = [c.replace("\\vrule height11pt width0pt", "").replace("\\vrule height12pt width0pt", "").strip() for c in r]
        if cells[0].replace("$", "").strip() == "n":
            header = []
            for c in cells[1:]:
                m = re.search(r"\^\{?\\?,?(\d)\\?!?\}?([SPDF])", c)
                header.append(m.group(1) + m.group(2) if m else c)
            continue
        if cells[0].strip():
            n, sub = cells[0].strip(), 0
        else:
            sub += 1
        for j, c in enumerate(cells[1:]):
            if not c:
                continue
            fn = re.search(r"\^([a-d])\$", c)
            who = fn.group(1) if fn else "this work"
            st = f"{n}^{header[j][0]}{header[j][1]}"
            add("K19", a, num, "tb:results", f"{st} ({who})", "ln k0", c,
                "dimensionless (ln k0 in units of hartree-based ln)",
                "calculation; uncertainty numerical, as printed")
    num, tab = get_table(tex, "tab:mass")
    for r in rows(tab)[1:]:
        st = label_text(r[0]).replace("$", "")
        for j, col in enumerate(["a_1", "a_2"], start=1):
            add("K19", a, num, "tab:mass", st, col, r[j], "dimensionless",
                "fit coefficient; no uncertainty printed")


def pyp16(d: Path):
    a = "1610.04060v1"
    tex = (d / a / "main.tex").read_text()
    meth = "calculation; uncertainty numerical, as printed"
    num, tab = get_table(tex, "oprsQ")
    for r in rows(tab)[2:]:
        key = label_text(r[0]).split("=")[0].replace("$", "").strip()
        for j, col in enumerate(["2^3S <Q>", "2^3S delta_M<Q>", "2^3P <Q>", "2^3P delta_M<Q>"], start=1):
            add("PYP16", a, num, "oprsQ", key, col, r[j], "atomic units", meth)
    num, tab = get_table(tex, "oprsQ2")
    for r in rows(tab)[1:]:
        key = label_text(r[0]).split("=")[0].replace("$", "").strip()
        for j, col in enumerate(["2^3S", "2^3P"], start=1):
            add("PYP16", a, num, "oprsQ2", key, col, r[j], "atomic units", meth)
    num, tab = get_table(tex, "Es")
    for r in rows(tab)[1:]:
        key = label_text(r[0]).replace("$", "")
        unit = "kHz" if "kHz" in key else "alpha^6 m^2/M (atomic units)"
        for j, col in enumerate(["2^3S", "2^3P"], start=1):
            add("PYP16", a, num, "Es", key, col, r[j], unit, meth)


def main():
    d = Path(sys.argv[1])
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).resolve().parents[1] / "reference_values_check.yaml"
    for f in (pyp21, ypp18, ypp22b, ppy17, k19, pyp16):
        f(d)
    doc = {
        "description": "S4 blind re-transcription (checker). Produced by "
                       "helium/targets/check/transcribe_check.py from arXiv LaTeX sources.",
        "not_transcribed": [
            "PYP20 (2004.12728v2): no numerical table for 2^3S/2^3P; its numbers appear as E_exch in PYP21 Table 5 (SOURCES.md).",
            "PYP21r (2012.00503v2) Table 1 (tab:Ei1): lists operators and diagrams only, no numbers.",
            "P06 (physics/0610122v3): PDF only; split off as task S3b.",
        ],
        "entries": ENTRIES,
    }
    # JSON is valid YAML 1.2 and needs no extra package (PyYAML is not in requirements.in).
    out.write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n")
    print(f"wrote {len(ENTRIES)} values to {out}")


if __name__ == "__main__":
    main()
