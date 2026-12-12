#!/usr/bin/env python3
"""Lead transcription for task S3: comparison numbers taken from the papers' arXiv LaTeX sources.

Downloads each paper's LaTeX source from arXiv into a cache folder (not committed;
the sources belong to their authors), extracts the tables listed in TABLES, and
writes helium/targets/reference_values.yaml.

The blind re-transcription (task S4) must not read this file or its output.

Run from the repository root:  python helium/targets/lead/transcribe.py [--cache DIR]
"""

import argparse
import gzip
import io
import pathlib
import re
import tarfile
import time
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[3]
OUT = ROOT / "helium" / "targets" / "reference_values.yaml"

PAPERS = {
    "PYP21": ("2103.01037v2", "10.1103/PhysRevA.103.042809"),
    "YPP18": ("1808.00806v3", "10.1103/PhysRevA.98.032503"),
    "YPP22b": ("2207.04722v1", "10.1140/epjd/s10053-022-00474-8"),
    "PPY17": ("1704.06902v4", "10.1103/PhysRevA.95.062510"),
    "K19": ("1905.08248v2", "10.1103/PhysRevA.100.012517"),
    "PYP16": ("1610.04060v1", "10.1103/PhysRevA.94.052508"),
    "C25": ("2501.02983v1", "10.1103/PhysRevA.111.012817"),
    # S3b: SOURCES.md recorded P06 as PDF-only, but on 2026-12-12 arXiv served the v3 LaTeX
    # source (h6hel.tex, dated 14 Nov 2007), so it is read like the others.
    "P06": ("physics/0610122v3", "10.1103/PhysRevA.74.062510"),
}

NRQED = "NRQED expansion in α; expectation values with variational explicitly correlated wave functions (authors' numerical results)"
TABLES = [
    # key, label, printed table number, claim, columns {index: column name}, unit, how obtained, options
    ("PYP21", "tab:ma7", 5, "T-002", {1: "2^3S", 2: "2^3P", 3: "He+(1S)"}, "alpha^7 m", NRQED,
     {"mhz_rows": ("[MHz]", "Prev. theory")}),
    ("PYP21", "tab:1", 1, "T-002", {1: "2^3S", 2: "2^3P"}, "alpha^7 m",
     "Relativistic correction to the Bethe logarithm, numerical evaluation (authors)", {}),
    ("PYP21", "tab:sec:2S1", 2, "T-002", {2: "2^3S"}, "not stated in the caption (see the paper)",
     "Second-order perturbation sums over intermediate states (authors)", {"label_cols": (0, 1)}),
    ("PYP21", "tab:sec:2P1", 3, "T-002", {2: "2^3P"}, "not stated in the caption (see the paper)",
     "Second-order perturbation sums over intermediate states (authors)", {"label_cols": (0, 1)}),
    ("PYP21", "oprsQ1", 4, "T-002", {2: "2^3S", 3: "2^3P"}, "atomic units (expectation value)",
     "Expectation value with the authors' variational wave function", {"label_cols": (0, 1)}),
    ("PYP21", "tab:5", 6, "T-003", {1: "(m/M)^0", 2: "(m/M)^1", 3: "(m/M)^2", 4: "(m/M)^3", 5: "Sum"}, "MHz",
     "Sum of NRQED contributions by order, with the constants listed in the caption", {"sections": True}),
    ("YPP18", "tab:1", 1, "T-002", {1: "2^3S", 2: "2^3P"}, "atomic units (caption)",
     "Numerical evaluation of the relativistic Bethe logarithm and its asymptotic constants (authors)", {}),
    ("YPP22b", "tab:S", 1, "T-002", {1: "beta_L1", 2: "beta_L2", 3: "beta_L3", 4: "beta_L"},
     "dimensionless coefficient (defined in the paper)",
     "Relativistic Bethe logarithm for helium-like ions; helium is the Z = 2 row", {"only_row": "2", "state": "2^3S"}),
    ("YPP22b", "tab:P", 2, "T-002", {1: "beta_L1", 2: "beta_L2", 3: "beta_L3", 4: "beta_L"},
     "dimensionless coefficient (defined in the paper)",
     "Relativistic Bethe logarithm for helium-like ions; helium is the Z = 2 row", {"only_row": "2", "state": "2^3P"}),
    ("PPY17", "tab:energy", 1, "T-003", {1: "(m/M)^0", 2: "(m/M)^1", 3: "(m/M)^2", 4: "(m/M)^3", 5: "Sum"}, "MHz",
     "Sum of NRQED contributions by order (2017 constants, listed in the caption)",
     {"sections": True, "keep_sections": ("2^3S", "2^3P")}),
    ("K19", "tb:results", 1, "T-003", {1: "n^1S", 2: "n^3S", 3: "n^1P", 4: "n^3P"}, "dimensionless (ln k0)",
     "Nonrelativistic Bethe logarithm, infinite nuclear mass, this-work rows only", {"only_row": "2"}),
    ("PYP16", "Es", 3, "T-003", {1: "2^3S", 2: "2^3P"}, "as printed (alpha^6 m^2/M terms; last row in kHz)",
     "Individual alpha^6 m^2/M recoil corrections to the ionization energy (authors)", {}),
    # Task S3b: Pachucki 2006 (P06). Only the 2^3S and 2^3P columns are taken (the task's scope).
    # Table I has no 2^3S column: the 2^3S operator values are in an earlier paper, not in P06.
    ("P06", "TBL1", 1, "T-003", {2: "2^3P"}, "atomic units (expectation value)",
     "Expectation value with the author's variational wave function (octuple precision; 2^3P centroid)", {}),
    ("P06", "TBL2", 2, "T-003", {3: "2^3S", 4: "2^3P"}, "alpha^6 m (atomic units of E^(6))",
     "Contributions to the ionization energy E^(6): first- and second-order matrix elements (authors)",
     {"merged": {("$E_C$", 4): "$E_B + E_C + E_D$ (one merged entry for the 2^3P centroid; "
                                 "caption: taken from K. Pachucki, J. Phys. B 35, 3087 (2002))"}}),
    ("P06", "TBL3", 3, "T-003", {3: "2^3S", 4: "2^3P"}, "MHz",
     "Contributions to the ionization energy (2006 CODATA-era constants in the caption); "
     "m alpha^7 is an estimate from hydrogenic values (Eq. 17); E_exp is from experiment", {}),
]

# Values in running text or special formats, entered by hand from the LaTeX source.
MANUAL = [
    {"key": "C25", "location": "Table 4 (tab:2), row 'This measurement'", "claim": "T-001",
     "quantity": "E_I(2^3S_1)/h, measured", "state": "2^3S_1", "printed": "1 152 842 742.7082(55)_stat(25)_sys",
     "value": "1152842742.7082", "uncertainty": "0.0055 (stat), 0.0025 (sys)", "unit": "MHz",
     "how_obtained": "Rydberg-series extrapolation of (1s)(np) 3P_J <- (1s)(2s) 3S_1 transitions (experiment)"},
    {"key": "C25", "location": "Table 4 (tab:2), row citing Patkos et al. 2021", "claim": "T-001",
     "quantity": "E_I(2^3S_1)/h, theory as quoted by C25", "state": "2^3S_1", "printed": "1 152 842 742.231(52)",
     "value": "1152842742.231", "uncertainty": "0.052", "unit": "MHz", "how_obtained": "Quoted from PYP21"},
    {"key": "C25", "location": "Table 4 (tab:2), row citing Clausen et al. 2021", "claim": "T-001",
     "quantity": "E_I(2^3S_1)/h, earlier measurement", "state": "2^3S_1", "printed": "1 152 842 742.640(32)",
     "value": "1152842742.640", "uncertainty": "0.032", "unit": "MHz",
     "how_obtained": "Earlier experiment via the 2^1S_0 <- 2^3S_1 interval (table footnote)"},
    # S3b: P06 running-text values for 2^3S and 2^3P (paragraphs after Table III).
    {"key": "P06", "location": "Text after Table III, para. 'The value for the 2^1S_0 state ...'", "claim": "T-003",
     "quantity": "E^(6), earlier result quoted from the author's previous work (ref. numstrip)", "state": "2^3S",
     "printed": "3.49693(50)", "value": "3.49693", "uncertainty": "0.00050", "unit": "alpha^6 m",
     "how_obtained": "Quoted earlier calculation"},
    {"key": "P06", "location": "Text after Table III, erratum paragraph on Ref. plamb", "claim": "T-003",
     "quantity": "<H'_EN> (notation of J. Phys. B 35, 3087 (2002)), corrected", "state": "2^3P",
     "printed": "11.903751", "value": "11.903751", "uncertainty": "", "unit": "alpha^6 m",
     "how_obtained": "Recomputed expectation value (author)"},
    {"key": "P06", "location": "Text after Table III, erratum paragraph on Ref. plamb", "claim": "T-003",
     "quantity": "second-order matrix element (notation of J. Phys. B 35, 3087 (2002))", "state": "2^3P",
     "printed": "-15.838656(9)", "value": "-15.838656", "uncertainty": "0.000009", "unit": "alpha^6 m",
     "how_obtained": "Second-order perturbation sum (author)"},
    {"key": "P06", "location": "Text after Table III, erratum paragraph on Ref. plamb", "claim": "T-003",
     "quantity": "<H'_EN> + second order - (-Z^6/16), corrected", "state": "2^3P",
     "printed": "0.049702(9)", "value": "0.049702", "uncertainty": "0.000009", "unit": "alpha^6 m",
     "how_obtained": "Sum of the two previous values plus Z^6/16 (author)"},
    {"key": "P06", "location": "Text after Table III, erratum paragraph on Ref. plamb", "claim": "T-003",
     "quantity": "same quantity, former (erroneous) result of J. Phys. B 35, 3087 (2002), Table II", "state": "2^3P",
     "printed": "0.140689(9)", "value": "0.140689", "uncertainty": "0.000009", "unit": "alpha^6 m",
     "how_obtained": "Quoted superseded value"},
    {"key": "P06", "location": "Text after Table III, erratum paragraph on Ref. plamb", "claim": "T-003",
     "quantity": "total m alpha^6 contribution, corrected 2002 calculation", "state": "2^3P",
     "printed": "-1.170188(9)", "value": "-1.170188", "uncertainty": "0.000009", "unit": "alpha^6 m",
     "how_obtained": "Corrected 2002 operator set (author); compare Table II total"},
    {"key": "P06", "location": "Text after Table III, para. on experimental ionization energies", "claim": "T-003",
     "quantity": "2^3S_1 - 3^3D_1 transition frequency, measured (Dorrer et al.)", "state": "2^3S",
     "printed": "786 823 850.002(56)", "value": "786823850.002", "uncertainty": "0.056", "unit": "MHz",
     "how_obtained": "Experiment, quoted"},
    {"key": "P06", "location": "Text after Table III, para. on experimental ionization energies", "claim": "T-003",
     "quantity": "3^3D_1 ionization energy, theory (Drake), used to get E_exp(2^3S)", "state": "2^3S",
     "printed": "366 018 892.97(2)", "value": "366018892.97", "uncertainty": "0.02", "unit": "MHz",
     "how_obtained": "Theory, quoted"},
    {"key": "P06", "location": "Text after Table III, para. on experimental ionization energies", "claim": "T-003",
     "quantity": "2^3S_1 - 2^3P transition frequency, measured (Cancio et al.)", "state": "2^3P",
     "printed": "276 736 495.6246(24)", "value": "276736495.6246", "uncertainty": "0.0024", "unit": "MHz",
     "how_obtained": "Experiment, quoted"},
]

NUMBER = re.compile(r"^([+-]?)(\d*)(?:\.(\d*))?(?:\((\d+(?:\.\d*)?)\))?$")


def fetch(arxiv_id, cache):
    """Return {filename: text} for the .tex files in an arXiv source package."""
    folder = cache / arxiv_id
    if not folder.is_dir() or not any(folder.glob("*.tex")):
        folder.mkdir(parents=True, exist_ok=True)
        request = urllib.request.Request(f"https://arxiv.org/e-print/{arxiv_id}",
                                         headers={"User-Agent": "helium-qed-open transcription"})
        data = urllib.request.urlopen(request, timeout=60).read()
        time.sleep(3)  # be polite to arXiv
        try:
            with tarfile.open(fileobj=io.BytesIO(data), mode="r:*") as tar:
                for member in tar.getmembers():
                    if member.isfile() and member.name.endswith(".tex") and "/" not in member.name.strip("./"):
                        (folder / pathlib.Path(member.name).name).write_bytes(tar.extractfile(member).read())
        except tarfile.ReadError:
            (folder / "main.tex").write_bytes(gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data)
    return {p.name: p.read_text(errors="replace") for p in folder.glob("*.tex")}


def table_body(sources, label):
    for text in sources.values():
        for m in re.finditer(r"\\begin\{table\*?\}(.*?)\\end\{table\*?\}", text, re.S):
            if "\\label{" + label + "}" in m.group(1):
                body = m.group(1)
                start = body.find("{", body.find("\\begin{tabular}") + len("\\begin{tabular}"))
                depth = 0  # skip the column spec {...}, which may contain nested braces
                for i in range(start, len(body)):
                    depth += {"{": 1, "}": -1}.get(body[i], 0)
                    if depth == 0:
                        start = i + 1
                        break
                return body[start:body.find("\\end{tabular}")]
    raise KeyError(label)


def rows_of(body):
    body = re.sub(r"(?<!\\)%[^\n]*", "", body)
    for raw in re.split(r"\\\\(?:\[[^\]]*\])?", body):
        row = " ".join(raw.replace("\\hline", " ").split())
        if row:
            yield [cell.strip() for cell in row.split("&")]


def clean_number(cell):
    text = re.sub(r"\\[,>;!]", "", cell)
    text = text.replace("$", "").replace("{", "").replace("}", "").replace("x", "").replace(" ", "")
    text = text.replace("\\cite", "")
    m = NUMBER.match(text)
    if not m or not (m.group(2) or m.group(3)):
        return None
    sign, whole, frac, unc = m.groups()
    whole = whole or "0"
    value = sign + whole + ("." + frac if frac else "")
    uncertainty = ""
    if unc:
        if "." in unc:
            uncertainty = unc.rstrip(".")
        else:
            places = len(frac or "")
            uncertainty = format(int(unc) / 10**places, f".{places}f") if places else unc
    return value, uncertainty, text


def label_text(cells, cols):
    return " ".join(" ".join(cells[c].split()) for c in cols if c < len(cells)).strip()


def records_for(entry, sources):
    key, label, number, claim, columns, unit, how, options = entry
    arxiv, doi = PAPERS[key]
    section = None
    out = []
    for cells in rows_of(table_body(sources, label)):
        if len(cells) == 1:
            m = re.search(r"(\d\^\d[SP])", cells[0].replace(" ", ""))
            if m:
                section = m.group(1)
            continue
        row_label = label_text(cells, options.get("label_cols", (0,)))
        if options.get("only_row") is not None and row_label != options["only_row"]:
            continue
        if options.get("sections") and options.get("keep_sections") and section not in options["keep_sections"]:
            continue
        for col, col_name in columns.items():
            if col >= len(cells):
                continue
            merged = options.get("merged", {}).get((row_label, col))
            cell = cells[col].replace("\\Biggr\\}", "") if merged else cells[col]
            parsed = clean_number(cell)
            if parsed is None:
                continue
            value, uncertainty, printed = parsed
            row_unit = unit
            if any(marker in row_label for marker in options.get("mhz_rows", ())):
                row_unit = "MHz"
            state = options.get("state") or (section if options.get("sections") else col_name)
            where = f"Table {number} ({label}), row '{row_label}'"
            if section and options.get("sections"):
                where += f" in the {section} block"
            where += f", column '{col_name}'"
            out.append({
                "key": key, "arxiv": arxiv, "doi": doi, "location": where, "claim": claim,
                "quantity": merged or row_label, "state": state, "printed": printed, "value": value,
                "uncertainty": uncertainty, "unit": row_unit, "how_obtained": how,
            })
    return out


def yaml_scalar(value):
    text = str(value)
    return '"' + text.replace("\\", "\\\\").replace('"', '\\"') + '"'


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--cache", type=pathlib.Path, default=ROOT / ".agent" / "arxiv-cache")
    args = parser.parse_args()
    records = []
    sources_cache = {}
    for entry in TABLES:
        key = entry[0]
        if key not in sources_cache:
            sources_cache[key] = fetch(PAPERS[key][0], args.cache)
        records += records_for(entry, sources_cache[key])
    for item in MANUAL:
        arxiv, doi = PAPERS[item["key"]]
        records.append({"arxiv": arxiv, "doi": doi, **item})
    lines = [
        "# Comparison targets transcribed for task S3 (lead transcription).",
        "# Source: the arXiv LaTeX source of each paper (version in 'arxiv'), read by",
        "# helium/targets/lead/transcribe.py; 'printed' is the number as it appears in the source.",
        "# 'uncertainty' is the printed uncertainty converted to the same units as 'value' (empty if none printed).",
        "# Status: transcribed, unchecked. A value counts as checked only after the blind S4",
        "# re-transcription matches it (helium/targets/compare_transcriptions.py).",
        "# P06 (Pachucki 2006) was added in task S3b (2^3S and 2^3P columns only).",
        f"# Records: {len(records)}",
        "",
        "values:",
    ]
    fields = ("key", "arxiv", "doi", "location", "claim", "quantity", "state", "printed", "value",
              "uncertainty", "unit", "how_obtained")
    for record in records:
        first = True
        for field in fields:
            prefix = "  - " if first else "    "
            lines.append(f"{prefix}{field}: {yaml_scalar(record.get(field, ''))}")
            first = False
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {len(records)} records to {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
