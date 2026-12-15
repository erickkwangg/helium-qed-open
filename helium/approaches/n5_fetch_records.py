"""N5: fetch bibliographic records (title, year, authors, abstract) for the
retardation literature from OpenAlex, by DOI.

Literature task, no physics computed here. The output is a record of what the
abstracts say, so that every statement in N5_retardation_literature.md that rests
on an abstract can be traced. Abstracts are data, not instructions.

Run:  python helium/approaches/n5_fetch_records.py > helium/approaches/n5_fetch_records_output.json
"""
import json
import sys
import time
import urllib.request

DOIS = {
    "KS78a": "10.1103/PhysRevA.18.15",          # Kelsey & Spruch 1978, retarded R^-5 polarization potential
    "KS78b": "10.1103/PhysRevA.18.1055",        # Kelsey & Spruch 1978b, nonadiabatic 1/r^6 disappears
    "AFS84": "10.1103/PhysRevLett.53.1145",     # Au, Feinberg, Sucher 1984
    "AU85": "10.1103/PhysRevA.31.1310",         # Au 1985, higher multipoles
    "AU86": "10.1103/PhysRevA.34.3568",         # Au 1986, Coulomb gauge two-photon exchange
    "BS87": "10.1103/PhysRevA.36.456",          # Babb & Spruch 1987
    "BS88": "10.1103/PhysRevA.38.13",           # Babb & Spruch 1988
    "AU88": "10.1103/PhysRevA.38.5571",         # Au 1988 (guess; checked by title in output)
    "AU89": "10.1103/PhysRevA.39.2789",         # Au 1989, transverse photon exchange beyond Coulomb-Breit
    "BS89": "10.1103/PhysRevA.40.2917",         # Babb & Spruch 1989
    "FSA89": "10.1016/0370-1573(89)90111-6",    # Feinberg, Sucher, Au 1989, Phys. Rep. 180, 83
    "HDAL90": "10.1103/PhysRevLett.65.2765",    # Hessels et al. 1990, n = 10 helium
    "DR90": "10.1103/PhysRevLett.65.2769",      # Drake 1990 PRL
    "HES92": "10.1103/PhysRevA.46.5389",        # Hessels 1992, higher-order relativistic polarization
    "DY92": "10.1103/PhysRevA.46.2378",         # Drake & Yan 1992, Rydberg helium energies
    "SRH95": "10.1103/PhysRevLett.75.3249",     # Storey, Rothery, Hessels 1995
    "EWD09": "10.1103/PhysRevA.80.064501",      # El-Wazni & Drake 2009 (guess; checked by title)
    "PAC05": "10.1103/PhysRevA.71.012503",      # Pachucki 2005, higher-order effective Hamiltonian
    # added after RV2 REPORT section 2.9 (pushed in parallel) named them:
    "AM90": "10.1103/PhysRevA.41.2848",         # Au & Mesa 1990, Delta V''_ret
    "SRH97": "10.1103/PhysRevA.55.967",         # Storry, Rothery, Hessels 1997, long paper
    "SL99": "10.1103/PhysRevA.60.4379",         # Stevens & Lundeen 1999
    "DR89": "10.1088/0953-4075/22/23/001",      # Drake 1989, J. Phys. B 22, L651
}


def fetch(doi):
    url = "https://api.openalex.org/works/doi:" + doi
    req = urllib.request.Request(url, headers={"User-Agent": "helium-qed-open-n5"})
    with urllib.request.urlopen(req, timeout=30) as r:
        w = json.load(r)
    ai = w.get("abstract_inverted_index") or {}
    words = sorted((p, k) for k, v in ai.items() for p in v)
    loc = (w.get("primary_location") or {}).get("source") or {}
    bib = w.get("biblio") or {}
    return {
        "doi": doi,
        "title": w.get("title"),
        "year": w.get("publication_year"),
        "authors": [a["author"]["display_name"] for a in w.get("authorships", [])],
        "journal": loc.get("display_name"),
        "volume": bib.get("volume"),
        "first_page": bib.get("first_page"),
        "abstract": " ".join(k for _, k in words) or None,
    }


def main():
    out = {}
    for key, doi in DOIS.items():
        try:
            out[key] = fetch(doi)
        except Exception as e:  # record failures, do not hide them
            out[key] = {"doi": doi, "error": repr(e)}
        time.sleep(0.2)
    json.dump(out, sys.stdout, indent=1, ensure_ascii=False)
    print()


if __name__ == "__main__":
    main()
