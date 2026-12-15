#!/usr/bin/env python3
"""RV3 item 1, step 0: print the *list of quantities* of RV2's section 1.1
without its values.

The task says: "Before opening RV2 section 1.1, re-transcribe from the sources
every input RV2 used for the 3D comparison (its section 1.1 list of
quantities, not its values)".  This script is the only way section 1.1 was
looked at before the blind transcription (rv3_inputs_blind.json) was committed.
It prints the section with every digit replaced by '#', except inside arXiv
identifiers and DOIs, which are source pointers and not values.

Usage:  python reviews/RV3/rv3_blind_list.py
"""
import pathlib
import re

REPORT = pathlib.Path(__file__).resolve().parents[1] / "RV2" / "REPORT.md"

KEEP = re.compile(
    r"(arXiv:\s?\d{4}\.\d{4,5}(?:v\d+)?"      # arXiv identifiers
    r"|physics/\d{7}(?:v\d+)?"                # old-style arXiv identifiers
    r"|10\.\d{4,9}/[^\s|)\]]+)"               # DOIs
)


def mask(line: str) -> str:
    out, pos = [], 0
    for m in KEEP.finditer(line):
        out.append(re.sub(r"\d", "#", line[pos:m.start()]))
        out.append(m.group(0))
        pos = m.end()
    out.append(re.sub(r"\d", "#", line[pos:]))
    return "".join(out)


def main() -> None:
    lines = REPORT.read_text(encoding="utf-8").splitlines()
    start = next(i for i, l in enumerate(lines) if l.startswith("### 1.1"))
    end = next(i for i in range(start + 1, len(lines)) if lines[i].startswith("#"))
    for l in lines[start:end]:
        print(mask(l))


if __name__ == "__main__":
    main()
