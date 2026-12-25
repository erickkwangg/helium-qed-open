"""W3c run 47: the stored rows of rule HE2P-E2 (helium/checks/w3c/he_el2p_rows/; NOTES.md sections 59 and 61).

Rule HE2P-E2's rows are computed once per basis by he_el2p_rows.py and stored as JSON: r2 at omega_Phi 5 and 6 (run 45),
r2 at omega_Phi 7 and the P0 panel of half at omega_Phi 6 (run 47). These tests check each stored file against the rule
without forming any integral over k: the rule's ladder, state, solves and precision; exactly the rule's grid nodes of the
panels it holds, each once; guard (a) at the 7th node of each panel held, guard (e) at the top node of P2 if P2 is held,
and every guard inside the rule's limit. A part file (one or two panels, written by `he_el2p_rows.py OMEGA LADDER WORKERS
PANELS`) must also agree with the other parts of the same basis on everything the build fixes (N_P, sizes, E, k0, A_D and
the k = 0 guards), since `merge` keeps the first part's copy only. A few seconds.
"""
import json
import os
import sys

import mpmath as mp
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
W3C = os.path.join(ROOT, "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import he_el2p  # noqa: E402

LADDERS = {"r2": ["10", "20", "40", "80", "160", "320", "640", "1280", "2560"],
           "half": ["10", "15", "20", "30", "40", "60", "80", "120", "160", "240", "320", "480", "640", "960", "1280",
                    "1920", "2560"]}
BUILD_KEYS = ("omega", "ladder", "steep", "N_P", "sizes", "E", "k0", "A_D", "solves", "prec", "(b)", "P_L2(0)",
              "mixed(0)", "guard(0)", "(c) solve", "(c) mixed", "basis limit")
FILES = sorted(f[:-5] for f in os.listdir(he_el2p.OUT) if f.endswith(".json"))


@pytest.fixture(autouse=True)
def _precision():
    dps = mp.mp.dps
    mp.mp.dps = 40
    yield
    mp.mp.dps = dps


def test_files_present():
    """At least the bases of runs 45 and 47; every file is a basis of the rule or a part of one."""
    assert {"r2_w5", "r2_w6", "r2_w7"} <= set(FILES)
    for name in FILES:
        base = name if name.count("_") == 1 else name.rsplit("_", 1)[0]
        assert base in he_el2p.BASES, name


@pytest.mark.parametrize("name", FILES)
def test_stored_rows(name):
    """The rule's ladder, omega_Phi, solves and precision; the grid nodes of the panels held, each once; the guards."""
    d = json.load(open(os.path.join(he_el2p.OUT, f"{name}.json")))
    base = name if name.count("_") == 1 else name.rsplit("_", 1)[0]
    ladder, omega = base.split("_w")
    assert d["ladder"] == ladder and d["omega"] == int(omega) == he_el2p.BASES[base]
    assert d["steep"] == LADDERS[ladder]
    assert d["solves"] == "approx" and d["prec"] == 384
    panels = d["panels"]
    assert panels and set(panels) <= {"P0", "P1", "P2"} and len(set(panels)) == len(panels)
    if base == name:
        assert sorted(panels) == ["P0", "P1", "P2"]
    grid = [g for g in he_el2p.grid() if g[0] in panels]
    ks = [r["k"] for r in d["rows"]]
    assert len(ks) == len(set(ks)) == 12 * len(panels)
    assert set(ks) == {g[2] for g in grid}
    for r in d["rows"]:
        assert (r["panel"], r["i"]) in {(g[0], g[1]) for g in grid if g[2] == r["k"]}
    a_rows = [r for r in d["rows"] if "(a)" in r]
    e_rows = [r for r in d["rows"] if "(e)" in r]
    assert sorted((r["panel"], r["i"]) for r in a_rows) == sorted((p, 6) for p in panels)
    assert [(r["panel"], r["i"]) for r in e_rows] == ([("P2", he_el2p.N_GRID - 1)] if "P2" in panels else [])
    lim = he_el2p.GUARD_LIMITS
    assert abs(mp.mpf(d["(b)"])) < lim["(b)"]
    assert abs(mp.mpf(d["(c) solve"])) < lim["(c) solve"]
    assert abs(mp.mpf(d["(c) mixed"])) < lim["(c) mixed"]
    for r in a_rows:
        assert abs(mp.mpf(r["(a)"])) < lim["(a)"]
    for r in e_rows:
        assert abs(mp.mpf(r["(e)"])) < lim["(e)"]
    assert max(float(r["rad"]) for r in d["rows"]) < 1e-30


def test_parts_agree():
    """Part files of one basis agree on everything the build fixes, and hold disjoint panels."""
    parts = {}
    for name in FILES:
        if name.count("_") == 2:
            parts.setdefault(name.rsplit("_", 1)[0], []).append(json.load(open(os.path.join(he_el2p.OUT,
                                                                                            f"{name}.json"))))
    for base, ds in parts.items():
        for d in ds[1:]:
            for key in BUILD_KEYS:
                assert d[key] == ds[0][key], (base, key)
        held = [p for d in ds for p in d["panels"]]
        assert len(held) == len(set(held)), base
        if base in FILES:                     # merged: its rows are exactly the parts' rows, its build the parts'
            m = json.load(open(os.path.join(he_el2p.OUT, f"{base}.json")))
            key = lambda r: (r["k"], r["kP"], r["kS"])                       # noqa: E731
            assert sorted(map(key, m["rows"])) == sorted(key(r) for d in ds for r in d["rows"])
            for k in BUILD_KEYS:
                assert m[k] == ds[0][k], (base, k)
