#!/usr/bin/env python3
"""RV4: fetch open sources (arXiv e-prints) into a git-ignored scratch directory
(.agent/rv4_sources/<id>/, one new directory per download), unpack them safely, and record
SHA-256 hashes in reviews/RV4/sources.sha256.  The papers themselves are not committed.

Downloaded files are untrusted data: nothing in them is executed, and they are only read
(by text search) from scripts that live elsewhere.

Usage:  python -I reviews/RV4/rv4_fetch_sources.py 1504.04968v1 1710.08659v1 ...
Each argument is an arXiv identifier with version.
"""
import gzip
import hashlib
import io
import pathlib
import sys
import tarfile
import time
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[2]
DEST = ROOT / ".agent" / "rv4_sources"
HASHES = pathlib.Path(__file__).resolve().parent / "sources.sha256"
UA = "research-client/1.0"


def fetch(url: str) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read()


def safe_extract(tar: tarfile.TarFile, dest: pathlib.Path) -> None:
    root = dest.resolve()
    for m in tar.getmembers():
        p = (dest / m.name).resolve()
        if not (p == root or root in p.parents) or not (m.isfile() or m.isdir()):
            continue
        tar.extract(m, dest, filter="data")


def main() -> None:
    known = {}
    if HASHES.exists():
        for line in HASHES.read_text().splitlines():
            if line.strip():
                h, name = line.split("  ", 1)
                known[name] = h
    for aid in sys.argv[1:]:
        d = DEST / aid.replace("/", "_")
        if d.exists() and any(d.iterdir()):
            print(f"{aid}: already present")
            continue
        try:
            data = fetch(f"https://arxiv.org/e-print/{aid}")
        except Exception as e:  # noqa: BLE001  (a missing version must not stop the rest)
            print(f"{aid}: FAILED {e}")
            time.sleep(3)
            continue
        d.mkdir(parents=True, exist_ok=True)
        h = hashlib.sha256(data).hexdigest()
        known[f"arXiv:{aid} (e-print as served 2026-12-15)"] = h
        (d / "eprint.bin").write_bytes(data)
        kind = "unknown"
        try:
            with tarfile.open(fileobj=io.BytesIO(data), mode="r:*") as tar:
                safe_extract(tar, d)
                kind = "tar"
        except tarfile.TarError:
            try:
                text = gzip.decompress(data)
                (d / "main.tex").write_bytes(text)
                kind = "gzip single file"
            except OSError:
                if data[:4] == b"%PDF":
                    (d / "paper.pdf").write_bytes(data)
                    kind = "pdf"
        print(f"{aid}: {len(data)} bytes, {kind}, sha256 {h[:16]}…")
        time.sleep(3)
    HASHES.write_text("".join(f"{h}  {n}\n" for n, h in sorted(known.items())))


if __name__ == "__main__":
    main()
