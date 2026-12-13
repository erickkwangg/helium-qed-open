"""Checks for task H0 (helium/approaches/H0_literature.md), offline.

- The committed search output is complete: every request answered HTTP 200, and the
  Crossref title search found both errata known before the search (positive controls).
- The counts quoted in the document equal those in the search output.
- Every "Found by" mark A (arXiv query), O (OpenAlex citations), I (INSPIRE citations) or
  C (Crossref) in the item tables is true: the item's identifier is in that part of the output.
- Every item has a non-empty "What it changes for A1" entry, and the document answers the
  task's question.
"""

import json
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parents[1]
DOC = ROOT / "helium" / "approaches" / "H0_literature.md"
OUT = ROOT / "helium" / "approaches" / "h0_search_output.json"

ARXIV_RE = re.compile(r"arXiv:(\d{4}\.\d{4,5})")
DOI_RE = re.compile(r"doi:(10\.\d{4,9}/[^\s,;()]+)", re.IGNORECASE)


def _load():
    return DOC.read_text(encoding="utf-8"), json.loads(OUT.read_text(encoding="utf-8"))


def _sets(out):
    arxiv = {h["id"].split("v")[0] for q in out["arxiv_queries"] for h in q["hits"]}
    arxiv |= {v["id"].split("v")[0] for v in out["arxiv_versions"]}
    openalex = {h["doi"].lower() for r in out["openalex_citing"] for h in r["hits"] if h["doi"]}
    inspire = set()
    for r in out["inspire_citing"]:
        for h in r["hits"]:
            inspire |= {a.split("v")[0] for a in h.get("arxiv", [])}
            inspire |= {d.lower() for d in h.get("doi", [])}
    crossref = {(h.get("doi") or "").lower() for r in out["crossref_queries"] for h in r["hits"]}
    crossref |= {(h.get("doi") or "").lower() for r in out["crossref_updates"]
                 for h in r["erratum_title_query"]}
    return arxiv, openalex, inspire, crossref


def _item_rows(doc):
    rows = []
    for line in doc.splitlines():
        m = re.match(r"^\| (E-[a-z]|[BCDF]\d+) \| (.*) \| ([A-Z, ]+) \| (.*) \|$", line)
        if m:
            rows.append(m.groups())
    return rows


def test_search_output_complete_and_controls_found():
    _, out = _load()
    statuses = [q["status"] for q in out["arxiv_queries"]]
    for r in out["crossref_updates"]:
        statuses += r["status"]
    statuses += [q["status"] for q in out["crossref_queries"]]
    assert statuses and all(s == 200 for s in statuses), statuses
    # INSPIRE: every lookup answered, except YPP22a, which INSPIRE does not index (404).
    inspire = {r["key"]: r["status"] for r in out["inspire_citing"]}
    assert inspire.pop("YPP22a") == 404 and all(s == 200 for s in inspire.values()), inspire
    controls = {r["key"]: r["known_erratum_found"] for r in out["crossref_updates"]
                if r["known_erratum"]}
    assert controls == {"YPP18": True, "PYP20": True}
    # The sources date from 2017 on, so any notice to them is from 2017 on: every notice-like
    # title found from 2017 on must be one of the two known errata.
    known = {r["known_erratum"] for r in out["crossref_updates"] if r["known_erratum"]}
    for r in out["crossref_updates"]:
        assert r["notices"] == [] and r["updated_by"] == []
        for h in r["erratum_title_query"]:
            year = (h.get("issued") or [None])[0]
            if h["notice"] and year is not None and year >= 2017:
                assert h["doi"] in known, (r["key"], h["doi"], h["title"][:80])


def test_quoted_counts_match_output():
    doc, out = _load()
    n_q = len(out["arxiv_queries"])
    n_hits = sum(len(q["hits"]) for q in out["arxiv_queries"])
    n_distinct = len({h["id"].split("v")[0] for q in out["arxiv_queries"] for h in q["hits"]})
    oa_total = sum(r["total"] for r in out["openalex_citing"])
    oa_distinct = len({h["doi"] or h["openalex"] for r in out["openalex_citing"] for h in r["hits"]})
    ins_total = sum(r["total"] for r in out["inspire_citing"] if r.get("total"))
    cr_hits = sum(len(r["hits"]) for r in out["crossref_queries"])
    assert f"| {n_q} queries on titles" in doc
    assert f"{n_hits} hits, {n_distinct} distinct papers" in doc
    assert f"{oa_total} citations, {oa_distinct} distinct works" in doc
    assert f"{ins_total} citations" in doc
    assert f"| {cr_hits} hits, almost all unrelated" in doc
    assert out["run_utc"] in doc
    versions = {v["id"] for v in out["arxiv_versions"]}
    assert versions == {"1808.00806v3", "2004.12728v2", "2012.00503v2", "2103.01037v2", "2206.14161v1",
                        "2207.04722v1", "2211.17062v1", "1704.06902v4", "2501.02983v1"}


def test_found_by_marks_are_true():
    doc, out = _load()
    arxiv, openalex, inspire, crossref = _sets(out)
    rows = _item_rows(doc)
    assert len(rows) >= 30, len(rows)
    for item_id, item, marks, change in rows:
        marks = {m.strip() for m in marks.split(",")}
        assert marks <= {"A", "O", "I", "C", "W", "S"}, (item_id, marks)
        assert change.strip(), item_id
        ax = set(ARXIV_RE.findall(item))
        dois = {d.lower().rstrip(".") for d in DOI_RE.findall(item)}
        if "A" in marks and item_id == "E-c":  # the version check, not a keyword hit
            assert len(out["arxiv_versions"]) == 9
        elif "A" in marks:
            assert ax and ax <= arxiv, (item_id, ax - arxiv)
        if "O" in marks:
            oa_forms = dois | {f"10.48550/arxiv.{a}" for a in ax}
            assert oa_forms & openalex, item_id
        if "I" in marks:
            assert (ax | dois) & inspire, item_id
        if "C" in marks:
            assert (dois & crossref) or item_id == "E-c", item_id


def test_document_answers_the_question():
    doc, _ = _load()
    assert "**No published work found resolves the discrepancy.**" in doc
    for heading in ("## 1. How the search was done", "### Limits", "## 5. Values later tasks need"):
        assert heading in doc
    assert "2024-01-01 to 2026-12-13" in doc
