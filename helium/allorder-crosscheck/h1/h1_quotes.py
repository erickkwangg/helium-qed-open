"""H1: confirm that every cited source line holds the quoted text (mechanical quote check).

Usage: python h1_quotes.py [ARXIV_SRC_DIR]
ARXIV_SRC_DIR holds the downloaded arXiv sources (default: $H1_ARXIV or ./arxiv/src). The script
checks each file's SHA-256 against h1_sources.csv, that each quote occurs on its cited line, and
that every new transcription in h1_inputs.csv is the cell of its stated column in its source row.
The committed output is h1_quotes_output.txt. The sources are not in the repository.
"""
import csv
import hashlib
import os
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent


def main(src_dir):
    src = pathlib.Path(src_dir)
    rows = list(csv.DictReader(open(HERE / "h1_sources.csv", newline="")))
    out, bad, cache = [], 0, {}
    for r in rows:
        f = src / r["file"]
        if r["file"] not in cache:
            data = f.read_bytes()
            sha = hashlib.sha256(data).hexdigest()
            cache[r["file"]] = (sha, data.decode("utf-8", errors="replace").splitlines())
        sha, lines = cache[r["file"]]
        ok_sha = sha == r["sha256"]
        n = int(r["line"])
        ok_line = r["quote"] in lines[n - 1]
        bad += (not ok_sha) + (not ok_line)
        out.append(f"{r['id']:20s} {r['key']:7s} line {n:5d}  sha256 {'OK' if ok_sha else 'MISMATCH'}  "
                   f"quote {'OK' if ok_line else 'NOT FOUND'}")
    quotes = {r["id"]: r["quote"] for r in rows}
    for r in csv.DictReader(open(HERE / "h1_inputs.csv", newline="")):
        cells = [c.strip().rstrip("\\").strip() for c in quotes[r["source_id"]].split("&")]
        ok = cells[int(r["col"])] == r["printed"]
        digits = r["printed"].replace("\\,", "").replace("x", "").replace("$", "").replace("(m/m_r)", "").strip()
        num_ok = digits == r["value"]
        bad += (not ok) + (not num_ok)
        out.append(f"input {r['name']}({r['state']}) = {r['value']}: printed string in {r['source_id']} "
                   f"column {r['col']} {'OK' if ok else 'NOT FOUND'}; value equals printed digits {'OK' if num_ok else 'NO'}")
    out.append(f"{len(rows)} source lines, {bad} problems")
    return "\n".join(out) + "\n", bad


if __name__ == "__main__":
    d = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("H1_ARXIV", "arxiv/src")
    text, bad = main(d)
    sys.stdout.write(text)
    sys.exit(1 if bad else 0)
