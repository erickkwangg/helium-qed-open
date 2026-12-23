"""W3c run 2: check jcp05_values.py against JCP05's own LaTeX source (TABLE I, rows n = 1 and 2), by machine.

The source is downloaded data: keep it outside the repository and run this with `python -I`, e.g.
    python -I helium/checks/w3c/check_jcp05_typing.py /path/to/nrqed4.tex
(arXiv:physics/0603123v1, `nrqed4.tex`, sha256 9004ca20a0632355...). It reads the table rows as text and parses
nothing else. Run 2's result: all 12 values OK (NOTES.md section 7).
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import jcp05_values as j  # noqa: E402

KEYS = ["beta1", "beta2", "beta3", "L", "H", "A60"]


def main(path):
    lines = open(path, encoding="utf-8").read().splitlines()
    bad = 0
    for line in lines[1218:1250]:                          # source lines 1219 to 1250 (TABLE I)
        m = re.match(r"\s*([12])\s*&(.*)\\\\", line)
        if not m:
            continue
        n = int(m.group(1))
        cells = [c.strip().replace("\\,", "") for c in m.group(2).split("&")]
        for k, c in zip(KEYS, cells):
            mm = re.match(r"(-?[0-9.]+)(?:\((\d+)\))?$", c)
            ok = mm is not None and (mm.group(1), mm.group(2)) == j.TABLE1[n][k]
            bad += not ok
            print(n, k, "source", mm.group(1) if mm else c, "typed", j.TABLE1[n][k], "OK" if ok else "MISMATCH")
    return bad


if __name__ == "__main__":
    sys.exit(1 if main(sys.argv[1]) else 0)
