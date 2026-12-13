#!/usr/bin/env python3
"""Literature search for task H0 (helium/approaches/H0_literature.md).

What this does: runs a fixed list of searches for work on the helium n = 2 triplet
ionization energies published or posted since 2024-01-01, and writes what each search
returned (identifier, date, title) to a JSON file. It computes no physics.

Services (all public, read-only, no account):
- arXiv API (export.arxiv.org/api/query): keyword and author queries on titles/abstracts,
  restricted to submission dates 2024-01-01 to the run date; and an id_list query giving
  the latest arXiv version of each source paper (a new version could carry an erratum).
- Crossref REST API: notices (errata, corrections) registered as updating each source DOI
  (filter "updates:<DOI>"), the "updated-by" field of each source record, a title search
  "Erratum <title>" for each source (APS registers no update relation for its errata; the two
  errata known before this search, to YPP18 and PYP20, are the positive controls), and
  bibliographic keyword queries for journal-only items.
- OpenAlex: works published since 2024-01-01 that cite each key paper.
- INSPIRE-HEP: records that cite each key arXiv paper (atomic physics is only partly indexed).

Downloaded responses are untrusted data. They are saved, one file per request, to a new
directory given on the command line (outside the repository), parsed with the standard
library only, and nothing in them is executed or followed.

Run from the repository root (the scratch directory must not exist yet):
    python -I helium/approaches/h0_search.py /tmp/h0_raw helium/approaches/h0_search_output.json
"""

import datetime as dt
import json
import pathlib
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

USER_AGENT = "literature-search-script/1.0 (python urllib)"
FROM_DATE = "2024-01-01"

# Source papers whose errata and citing works are searched (keys as in helium/targets/SOURCES.md).
SOURCES = {
    "YPP18": {"arxiv": "1808.00806", "doi": "10.1103/PhysRevA.98.032503",
              "title": "Relativistic corrections to the Bethe logarithm for the 2 3S and 2 3P states of He"},
    "PYP20": {"arxiv": "2004.12728", "doi": "10.1103/PhysRevA.101.062516",
              "title": "Nonradiative alpha 7 m QED effects in the Lamb shift of helium triplet states"},
    "PYP21r": {"arxiv": "2012.00503", "doi": "10.1103/PhysRevA.103.012803",
               "title": "Radiative alpha 7 m QED contribution to the helium Lamb shift"},
    "PYP21": {"arxiv": "2103.01037", "doi": "10.1103/PhysRevA.103.042809",
              "title": "Complete alpha 7 m Lamb shift of helium triplet states"},
    "YPP22a": {"arxiv": "2206.14161", "doi": "10.1103/PhysRevA.106.022815",
               "title": "QED calculations of energy levels of helium-like ions with 5 <= Z <= 30"},
    "YPP22b": {"arxiv": "2207.04722", "doi": "10.1140/epjd/s10053-022-00474-8",
               "title": "Relativistic Bethe logarithm for triplet states of helium-like ions"},
    "YPP23": {"arxiv": "2211.17062", "doi": "10.1103/PhysRevA.107.012810",
              "title": "QED m alpha 7 effects for triplet states of helium-like ions"},
    "PPY17": {"arxiv": "1704.06902", "doi": "10.1103/PhysRevA.95.062510",
              "title": "Testing fundamental interactions on the helium atom"},
    "C25": {"arxiv": "2501.02983", "doi": "10.1103/PhysRevA.111.012817",
            "title": "Metrology in a two-electron atom: the ionization energy of metastable triplet helium"},
}
# Errata known before this search (helium/targets/SOURCES.md): positive controls for the
# Crossref title search. If the search misses one of them, the search is not trusted.
KNOWN_ERRATA = {"YPP18": "10.1103/physreva.103.029901", "PYP20": "10.1103/physreva.103.029902"}
NOTICE_WORDS = ("erratum", "publisher's note", "publisher’s note", "correction", "comment on", "reply to")
# Papers whose citing works are listed (OpenAlex, INSPIRE): the alpha^7 result, its parts,
# the He-like-ion comparison and the measurement.
CITED_KEYS = ["PYP21", "PYP20", "PYP21r", "YPP23", "YPP22a", "C25"]

# arXiv keyword queries (titles and abstracts). Each is ANDed with the date window.
ARXIV_QUERIES = [
    'abs:helium AND abs:"ionization energy"',
    'abs:helium AND abs:QED',
    'abs:helium AND abs:"Lamb shift"',
    'abs:helium AND abs:"Bethe logarithm"',
    'abs:helium AND abs:"fine structure" AND abs:2P',
    'abs:helium AND abs:triplet AND abs:spectroscopy',
    'abs:helium AND abs:metastable AND abs:frequency',
    'abs:helium AND abs:Rydberg AND abs:energy',
    'abs:helium AND abs:"isotope shift"',
    'abs:helium AND (abs:discrepancy OR abs:anomaly OR abs:tension OR abs:disagreement)',
    'abs:helium AND (abs:boson OR abs:"new physics" OR abs:"fifth force" OR abs:"new interaction")',
    'abs:"helium-like" AND abs:QED',
    'abs:"two-electron" AND abs:QED',
    'abs:helium AND abs:"charge radius"',
    'abs:helium AND abs:relativistic AND abs:correlated',
    'abs:helium AND abs:singlet AND abs:energy AND abs:QED',
    'abs:helium AND abs:"higher-order" AND abs:corrections',
    'abs:positronium AND abs:helium',
    'au:Pachucki',
    'au:Yerokhin',
    'au:Patkos',
    'au:Drake AND abs:helium',
    'au:Merkt AND abs:helium',
    'au:Korobov',
    'au:Yan AND abs:helium',
    'au:Zhong AND abs:helium',
    'au:Hu AND abs:helium AND abs:transition',
    'au:Eikema AND abs:helium',
    'au:Hessels AND abs:helium',
    'au:Shi AND abs:helium AND abs:energies',
    'au:Jentschura AND (abs:helium OR abs:"two-electron")',
    'au:Shabaev AND abs:"helium-like"',
    'au:Puchalski',
]

# Crossref bibliographic keyword queries (journal-only items), from FROM_DATE on.
CROSSREF_QUERIES = [
    "helium ionization energy metastable triplet QED",
    "helium 2 3S 2 3P QED alpha^7 correction",
    "helium Lamb shift triplet states higher-order QED",
    "helium energy levels discrepancy theory experiment",
    "helium-like ions QED triplet states",
    "helium singlet states QED correction 2 1S",
]


class Fetcher:
    def __init__(self, raw_dir):
        self.raw_dir = raw_dir
        self.count = 0

    def get(self, url, pause):
        """Fetch url, save the raw bytes to the scratch directory, return (status, bytes, file)."""
        self.count += 1
        path = self.raw_dir / f"{self.count:03d}.dat"
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        status, data = None, b""
        for attempt in range(3):
            try:
                with urllib.request.urlopen(req, timeout=60) as resp:
                    status, data = resp.status, resp.read()
                break
            except urllib.error.HTTPError as err:
                status, data = err.code, b""
                if err.code not in (429, 500, 502, 503, 504):
                    break
            except (urllib.error.URLError, TimeoutError) as err:
                status, data = f"error: {err}", b""
            time.sleep(pause * (attempt + 2))
        path.write_bytes(data)
        time.sleep(pause)
        return status, data, path.name


ATOM = "{http://www.w3.org/2005/Atom}"
ARXIV_NS = "{http://arxiv.org/schemas/atom}"
OPENSEARCH = "{http://a9.com/-/spec/opensearch/1.1/}"


def parse_arxiv(data):
    root = ET.fromstring(data)
    total = root.findtext(f"{OPENSEARCH}totalResults")
    hits = []
    for entry in root.findall(f"{ATOM}entry"):
        abs_url = entry.findtext(f"{ATOM}id") or ""
        prim = entry.find(f"{ARXIV_NS}primary_category")
        hits.append({
            "id": abs_url.rsplit("/abs/", 1)[-1],
            "published": (entry.findtext(f"{ATOM}published") or "")[:10],
            "updated": (entry.findtext(f"{ATOM}updated") or "")[:10],
            "title": " ".join((entry.findtext(f"{ATOM}title") or "").split()),
            "primary": prim.get("term") if prim is not None else "",
            "authors": [a.findtext(f"{ATOM}name") for a in entry.findall(f"{ATOM}author")][:6],
            "doi": entry.findtext(f"{ARXIV_NS}doi") or "",
            "journal_ref": " ".join((entry.findtext(f"{ARXIV_NS}journal_ref") or "").split()),
        })
    return (int(total) if total and total.isdigit() else None), hits


def arxiv_url(query, to_stamp, max_results=200):
    full = f"({query}) AND submittedDate:[202401010000 TO {to_stamp}]"
    params = urllib.parse.urlencode({
        "search_query": full, "start": 0, "max_results": max_results,
        "sortBy": "submittedDate", "sortOrder": "descending"})
    return "https://export.arxiv.org/api/query?" + params, full


def main(raw_dir, out_path):
    raw_dir = pathlib.Path(raw_dir)
    raw_dir.mkdir(parents=False, exist_ok=False)  # must be a new, empty directory
    fetch = Fetcher(raw_dir)
    now = dt.datetime.now(dt.timezone.utc)
    to_stamp = now.strftime("%Y%m%d%H%M")
    out = {"run_utc": now.strftime("%Y-%m-%d %H:%M UTC"), "from_date": FROM_DATE,
           "arxiv_queries": [], "arxiv_versions": [], "crossref_updates": [],
           "crossref_queries": [], "openalex_citing": [], "inspire_citing": []}

    # 1. arXiv keyword and author queries.
    for q in ARXIV_QUERIES:
        url, full = arxiv_url(q, to_stamp)
        status, data, fname = fetch.get(url, pause=3.5)
        rec = {"query": full, "status": status, "raw": fname}
        try:
            rec["total"], rec["hits"] = parse_arxiv(data)
        except ET.ParseError as err:
            rec["total"], rec["hits"], rec["error"] = None, [], str(err)
        out["arxiv_queries"].append(rec)
        print(f"arXiv {rec['total']!s:>5}  {q}", flush=True)

    # 2. Latest arXiv version of each source paper.
    ids = ",".join(s["arxiv"] for s in SOURCES.values())
    url = "https://export.arxiv.org/api/query?" + urllib.parse.urlencode(
        {"id_list": ids, "max_results": len(SOURCES)})
    status, data, fname = fetch.get(url, pause=3.5)
    _, hits = parse_arxiv(data)
    for h in hits:
        out["arxiv_versions"].append({k: h[k] for k in ("id", "published", "updated", "title", "doi", "journal_ref")})
    print(f"arXiv versions: {[h['id'] for h in hits]}", flush=True)

    # 3. Crossref: notices updating each source DOI, and the record's own "updated-by" field.
    for key, s in SOURCES.items():
        doi = s["doi"]
        url = "https://api.crossref.org/works?" + urllib.parse.urlencode(
            {"filter": f"updates:{doi}", "rows": 50})
        status, data, fname = fetch.get(url, pause=1.0)
        items = []
        try:
            for it in json.loads(data or b"{}").get("message", {}).get("items", []):
                items.append({"doi": it.get("DOI"), "type": it.get("type"),
                              "title": " ".join((it.get("title") or [""])[0].split()),
                              "issued": it.get("issued", {}).get("date-parts", [[None]])[0],
                              "update_to": it.get("update-to", [])})
        except json.JSONDecodeError as err:
            items = [{"error": str(err)}]
        url2 = "https://api.crossref.org/works/" + urllib.parse.quote(doi)
        status2, data2, fname2 = fetch.get(url2, pause=1.0)
        updated_by = []
        try:
            msg = json.loads(data2 or b"{}").get("message", {})
            updated_by = msg.get("updated-by", [])
        except json.JSONDecodeError as err:
            updated_by = [{"error": str(err)}]
        # APS registers no update relation for its errata (the two known errata do not appear
        # above), so search the titles too: "Erratum: <title>" is how APS names them.
        url3 = "https://api.crossref.org/works?" + urllib.parse.urlencode(
            {"query.bibliographic": "Erratum " + s["title"], "rows": 10,
             "select": "DOI,title,issued,type,container-title"})
        status3, data3, fname3 = fetch.get(url3, pause=1.0)
        title_hits = []
        try:
            for it in json.loads(data3 or b"{}").get("message", {}).get("items", []):
                title = " ".join((it.get("title") or [""])[0].split())
                title_hits.append({"doi": (it.get("DOI") or "").lower(), "type": it.get("type"),
                                   "title": title,
                                   "issued": it.get("issued", {}).get("date-parts", [[None]])[0],
                                   "notice": title.lower().startswith(NOTICE_WORDS)})
        except json.JSONDecodeError as err:
            title_hits = [{"error": str(err)}]
        control = KNOWN_ERRATA.get(key)
        found = None if control is None else any(h.get("doi") == control for h in title_hits)
        out["crossref_updates"].append({"key": key, "doi": doi, "status": [status, status2, status3],
                                        "raw": [fname, fname2, fname3], "notices": items,
                                        "updated_by": updated_by, "erratum_title_query": title_hits,
                                        "known_erratum": control, "known_erratum_found": found})
        n_notice = sum(1 for h in title_hits if h.get("notice"))
        print(f"Crossref {key}: {len(items)} update notices, updated-by {len(updated_by)}, "
              f"{n_notice} notice-like titles in top {len(title_hits)}, known erratum found: {found}",
              flush=True)

    # 4. Crossref bibliographic queries (journal-only items).
    for q in CROSSREF_QUERIES:
        url = "https://api.crossref.org/works?" + urllib.parse.urlencode(
            {"query.bibliographic": q, "filter": f"from-pub-date:{FROM_DATE}", "rows": 40,
             "select": "DOI,title,issued,container-title,type"})
        status, data, fname = fetch.get(url, pause=1.0)
        hits = []
        try:
            for it in json.loads(data or b"{}").get("message", {}).get("items", []):
                hits.append({"doi": it.get("DOI"), "type": it.get("type"),
                             "title": " ".join((it.get("title") or [""])[0].split()),
                             "journal": (it.get("container-title") or [""])[0],
                             "issued": it.get("issued", {}).get("date-parts", [[None]])[0]})
        except json.JSONDecodeError as err:
            hits = [{"error": str(err)}]
        out["crossref_queries"].append({"query": q, "filter": f"from-pub-date:{FROM_DATE}",
                                        "status": status, "raw": fname, "hits": hits})
        print(f"Crossref query {len(hits):>3}  {q}", flush=True)

    # 5. OpenAlex: works since FROM_DATE citing each key paper.
    for key in CITED_KEYS:
        doi = SOURCES[key]["doi"]
        status, data, fname = fetch.get("https://api.openalex.org/works/doi:" + doi, pause=1.0)
        try:
            wid = json.loads(data or b"{}").get("id", "").rsplit("/", 1)[-1]
        except json.JSONDecodeError:
            wid = ""
        rec = {"key": key, "doi": doi, "openalex_id": wid, "hits": []}
        if wid:
            url = "https://api.openalex.org/works?" + urllib.parse.urlencode(
                {"filter": f"cites:{wid},from_publication_date:{FROM_DATE}", "per-page": 200,
                 "select": "id,doi,title,publication_date,type,primary_location"})
            status, data, fname2 = fetch.get(url, pause=1.0)
            try:
                msg = json.loads(data or b"{}")
                rec["total"] = msg.get("meta", {}).get("count")
                for it in msg.get("results", []):
                    loc = it.get("primary_location") or {}
                    src = (loc.get("source") or {}).get("display_name", "")
                    rec["hits"].append({"openalex": (it.get("id") or "").rsplit("/", 1)[-1],
                                        "doi": (it.get("doi") or "").replace("https://doi.org/", ""),
                                        "title": " ".join((it.get("title") or "").split()),
                                        "date": it.get("publication_date"), "type": it.get("type"),
                                        "venue": src})
            except json.JSONDecodeError as err:
                rec["error"] = str(err)
            rec["raw"] = [fname, fname2]
        out["openalex_citing"].append(rec)
        print(f"OpenAlex citing {key}: {rec.get('total')}", flush=True)

    # 6. INSPIRE-HEP: records citing each key arXiv paper. "refersto:arxiv:<id>" is not parsed
    # (it returns the whole database), so look up the record number first.
    for key in CITED_KEYS:
        arx = SOURCES[key]["arxiv"]
        status0, data0, fname0 = fetch.get("https://inspirehep.net/api/arxiv/" + arx, pause=1.0)
        try:
            recid = json.loads(data0 or b"{}").get("metadata", {}).get("control_number")
        except json.JSONDecodeError:
            recid = None
        rec = {"key": key, "arxiv": arx, "recid": recid, "hits": []}
        if recid is None:
            rec.update({"status": status0, "raw": fname0, "total": None})
            out["inspire_citing"].append(rec)
            print(f"INSPIRE citing {key}: record not found", flush=True)
            continue
        url = "https://inspirehep.net/api/literature?" + urllib.parse.urlencode(
            {"q": f"refersto:recid:{recid}", "size": 100, "sort": "mostrecent",
             "fields": "titles,arxiv_eprints,dois,earliest_date"})
        status, data, fname = fetch.get(url, pause=1.0)
        rec.update({"status": status, "raw": [fname0, fname]})
        try:
            msg = json.loads(data or b"{}")
            rec["total"] = msg.get("hits", {}).get("total")
            for it in msg.get("hits", {}).get("hits", []):
                md = it.get("metadata", {})
                rec["hits"].append({
                    "title": " ".join(((md.get("titles") or [{}])[0].get("title") or "").split()),
                    "arxiv": [e.get("value") for e in md.get("arxiv_eprints", [])],
                    "doi": [d.get("value") for d in md.get("dois", [])],
                    "date": md.get("earliest_date")})
        except json.JSONDecodeError as err:
            rec["error"] = str(err)
        out["inspire_citing"].append(rec)
        print(f"INSPIRE citing {key}: {rec.get('total')}", flush=True)

    pathlib.Path(out_path).write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n")
    print(f"wrote {out_path}; {fetch.count} requests; raw responses in {raw_dir}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
