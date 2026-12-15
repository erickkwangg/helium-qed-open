#!/usr/bin/env python3
"""RV3: fetch bibliographic records and abstracts from OpenAlex by DOI (or
search by title), for papers whose full text is not open.  Output is appended
to .agent/rv3_sources/openalex/<slug>.json (git-ignored); the abstracts are
printed.  Only public GET requests; no project details are sent.

Usage:
  python reviews/RV3/rv3_openalex.py doi 10.1103/PhysRevA.94.062507 [more DOIs]
  python reviews/RV3/rv3_openalex.py search "title words" [n]
"""
import json
import pathlib
import re
import sys
import time
import urllib.parse
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[2]
DEST = ROOT / ".agent" / "rv3_sources" / "openalex"
UA = "research-client/1.0"


def get(url: str) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read().decode("utf-8"))


def abstract(rec: dict) -> str:
    inv = rec.get("abstract_inverted_index") or {}
    pos = {}
    for word, places in inv.items():
        for p in places:
            pos[p] = word
    return " ".join(pos[i] for i in sorted(pos))


def show(rec: dict) -> None:
    authors = ", ".join(a["author"]["display_name"] for a in rec.get("authorships", [])[:8])
    loc = rec.get("primary_location") or {}
    src = (loc.get("source") or {}).get("display_name")
    oa = (rec.get("open_access") or {}).get("oa_url")
    print(f"TITLE: {rec.get('title')}\nAUTHORS: {authors}\nVENUE: {src}, {rec.get('publication_year')}"
          f"\nDOI: {rec.get('doi')}\nOA: {oa}\nCITED_BY: {rec.get('cited_by_count')}"
          f"\nABSTRACT: {abstract(rec)}\n")


def main() -> None:
    DEST.mkdir(parents=True, exist_ok=True)
    mode = sys.argv[1]
    if mode == "doi":
        for doi in sys.argv[2:]:
            try:
                rec = get("https://api.openalex.org/works/doi:" + urllib.parse.quote(doi, safe="/"))
            except Exception as e:  # noqa: BLE001
                print(f"{doi}: FAILED {e}\n")
                continue
            (DEST / (re.sub(r"[^A-Za-z0-9]+", "_", doi) + ".json")).write_text(json.dumps(rec))
            show(rec)
            time.sleep(1)
    elif mode == "search":
        n = int(sys.argv[3]) if len(sys.argv) > 3 else 5
        res = get("https://api.openalex.org/works?per-page=%d&search=%s" % (n, urllib.parse.quote(sys.argv[2])))
        for rec in res.get("results", []):
            show(rec)
    elif mode == "cites":
        # works citing the given OpenAlex id (W...), newest first
        n = int(sys.argv[3]) if len(sys.argv) > 3 else 25
        res = get("https://api.openalex.org/works?per-page=%d&sort=publication_date:desc&filter=cites:%s" % (n, sys.argv[2]))
        for rec in res.get("results", []):
            authors = ", ".join(a["author"]["display_name"] for a in rec.get("authorships", [])[:4])
            print(f"{rec.get('publication_date')} | {rec.get('title')} | {authors} | {rec.get('doi')} | {rec.get('id')}")


if __name__ == "__main__":
    main()
