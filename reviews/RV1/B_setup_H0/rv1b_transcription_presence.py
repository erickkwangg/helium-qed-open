#!/usr/bin/env python3
"""RV1 area B: a third, mechanical reading of the transcribed comparison targets (S3, S3b, S4).

For every record of helium/targets/reference_values.yaml whose arXiv e-print the reviewer has on
disk (hash-checked, reviews/RV1/sources.sha256), test that the 'printed' number occurs in the
LaTeX source, after removing spacing commands.  This cannot tell whether a number sits in the
right row and column (S4's blind re-transcription does that); it catches typing slips.

Run:  python3 -I -B rv1b_transcription_presence.py /tmp/rv1_src
"""
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[2]


def norm(t):
    t = t.replace("$-$", "-").replace("\\,", "").replace("~", "").replace("$", "").replace("\\phantom{-}", "")
    t = t.replace("\\mathrm", "").replace("{", "").replace("}", "").replace("\\ ", "")
    t = re.sub(r"\s+", "", t)
    # some tables align on the decimal point with a column character "x": 33.184x142629, -804.x306(5)
    t = re.sub(r"(?<=[0-9.])x(?=[0-9(])", "", t)
    return t


def records(path):
    recs, cur = [], None
    for line in path.read_text(encoding="utf-8").split("\n"):
        m = re.match(r'\s+- key: "(.*)"', line)
        if m:
            cur = {"key": m.group(1)}
            recs.append(cur)
            continue
        m = re.match(r'\s+(\w+): "(.*)"\s*$', line)
        if m and cur is not None:
            cur[m.group(1)] = m.group(2)
    return recs


def main():
    src = pathlib.Path(sys.argv[1])
    out = []
    w = out.append
    w("RV1 area B: presence of every transcribed 'printed' value in the LaTeX source (exploratory, D-004)")
    texts = {}
    for d in sorted(src.iterdir()):
        x = d / "x"
        if x.is_dir():
            texts[d.name] = norm("\n".join(p.read_text(encoding="utf-8", errors="replace") for p in sorted(x.glob("*.tex"))))
    recs = records(REPO / "helium/targets/reference_values.yaml")
    w("records in reference_values.yaml: %d" % len(recs))
    by = {}
    for r in recs:
        by.setdefault(r.get("arxiv", "?"), []).append(r)
    for arx, rs in sorted(by.items()):
        if arx not in texts:
            w("  %-14s %3d records: source not on the reviewer's disk, not checked" % (arx, len(rs)))
            continue
        missing = [r for r in rs if norm(r.get("printed", "")) not in texts[arx]]
        w("  %-14s %3d records: %d found, %d not found" % (arx, len(rs), len(rs) - len(missing), len(missing)))
        for r in missing[:12]:
            w("       not found: %s | %s" % (r.get("printed"), r.get("location")))
    (HERE / "rv1b_transcription_presence_output.txt").write_text("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
