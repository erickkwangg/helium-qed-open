#!/usr/bin/env python3
"""Task S3b: confirm each P06 value read from the LaTeX source also appears in the arXiv PDF.

The LaTeX source (h6hel.tex) and the PDF of arXiv:physics/0610122v3 are separate files on
arXiv; this checks that the printed digits of every P06 record in reference_values.yaml occur
in `pdftotext -layout` output of the PDF. It guards against the source differing from what
was typeset. It is not a blind re-transcription (that is a separate checker task).

Run from the repository root:  python helium/targets/lead/check_p06_pdf.py PDF
Get the PDF from https://arxiv.org/pdf/physics/0610122v3 (not committed).
"""
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tests"))
from test_p06_lead import P06  # noqa: E402


def digits(text):
    """Map minus signs to '-', drop spaces and thin spaces."""
    return re.sub(r"\s", "", text.replace("−", "-"))


def main(pdf):
    text = subprocess.run(["pdftotext", "-layout", pdf, "-"], capture_output=True, text=True, check=True).stdout
    flat = digits(text)
    missing = []
    for r in P06:
        printed = digits(r["printed"])
        if printed not in flat:
            missing.append((r["location"], r["printed"]))
    print(f"{len(P06) - len(missing)} of {len(P06)} P06 values found in the PDF text")
    for loc, printed in missing:
        print("  NOT FOUND:", printed, "at", loc)
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
