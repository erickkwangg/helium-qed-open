"""R3c (blind checker), run 27: rule DX-4 for D_B (helium/checks/r3c/dx_rule4.py, NOTES.md 8bg). The rule is applied to DX-3's
committed points with made-up check points (no solve), and its store loader is checked against dx_rule3's on committed stores.
Nothing here reads a published or lead value."""
import json
import os
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
R3C = os.path.join(ROOT, "helium", "checks", "r3c")
sys.path.insert(0, R3C)
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import db_store  # noqa: E402
import dx_rule1  # noqa: E402
import dx_rule3 as d3  # noqa: E402
import dx_rule4 as d4  # noqa: E402
import xbc_rule1 as xr  # noqa: E402


def _dx3_points():
    P, c = {}, {}
    for part in ("main", "psi"):
        with open(os.path.join(R3C, "out", f"dx_rule3_points_{part}.json")) as fh:
            z = json.load(fh)
        P.update(z["points"])
        c.update(z["consistent"])
    return P, c


def _eb1():
    import eb_rule2
    return eb_rule2.load_eb1_points()


def _made_up_p4(P3, t12=3.0e-7, dq12=1e-10, repro=0.0):
    c11, c11q = P3["C11"][0], P3["C11' (second rule pair)"][0]
    return {"C12": [c11 + t12, 1e-5, 0.0, 0.0, 1.0, 0.03], "C12'": [c11 + t12 + dq12, 0.0, 0.0, 0.0, 1.0, 0.03],
            "C11 (this solve)": [c11 * (1 + repro), 0.0, 0, 0, 0, 0], "C11' (this solve)": [c11q, 0.0, 0, 0, 0, 0]}


def test_paths_extra_gives_dx_rule3s_files():
    for quad in ("ladder4", "ladder5"):
        assert d4.paths_extra(11, 10, quad) == (xr.x_path("B", 14, quad, True), dx_rule1.d_path("B", 14, quad, True),
                                                db_store.path(14, 11, d3.QS[quad], 10))
        assert all(os.path.exists(p) for p in d4.paths_extra(11, 10, quad))


def test_load_files_equals_dx_rule3_load():
    for quad in ("ladder4", "ladder5"):
        a = d3.load(14, quad, extra=True)
        b = d4.load_files(*d4.paths_extra(11, 10, quad))
        assert a[0] == b[0] and a[2] == b[2] and a[3] == b[3] and a[4:] == b[4:]
        assert set(a[1]) == set(b[1])
        for key in a[1]:
            assert np.array_equal(a[1][key], b[1][key])


def test_prims12_is_what_n12_adds():
    import run_ebc
    p12 = d4.prims12()
    n11 = set(xr.keyed(run_ebc.ladder_basis(11, d3.SIGN, xr.DEEP)))
    n12 = xr.keyed(run_ebc.ladder_basis(12, d3.SIGN, xr.DEEP))
    assert len(p12) == 116 == len(n12) - len(n11)
    assert not any(tuple(p) in n11 for p in p12)
    allp = d3._eb_prims(14) + d3._eb_prims(14, extra=True) + p12
    assert sorted(map(tuple, allp)) == sorted(n12)


def test_rule_on_dx3_points_with_passing_checks():
    P3, c3 = _dx3_points()
    r = d4.apply(P3, _made_up_p4(P3), c3, {"made up": True}, _eb1())
    assert all(r["guards"].values()), r["guards"]
    assert r["value"] == P3["C11"][0]
    t10 = P3["F14_n10"][0] - P3["F14_n9"][0]
    t11 = P3["C11"][0] - P3["F14_n10"][0]
    parts = r["parts of u"]
    assert parts["degree"] == pytest.approx(10 * max(abs(t10), abs(t11)), rel=1e-12)
    assert parts["e11"] == pytest.approx(abs(P3["C11' (second rule pair)"][0] - P3["C11"][0]), rel=1e-12)
    assert r["u"] == pytest.approx(sum(parts.values()), rel=1e-12)
    # the depth and psi parts are DX-3's (out/dx_rule3.json)
    with open(os.path.join(R3C, "out", "dx_rule3.json")) as fh:
        p3 = json.load(fh)["D_B"]["parts of u"]
    assert parts["depth"] == pytest.approx(p3["depth"], rel=1e-12)
    assert parts["psi"] == pytest.approx(p3["psi"], rel=1e-12)
    assert 4.2e-6 < r["u"] < 4.5e-6


def test_rule_fails_on_each_new_check():
    P3, c3 = _dx3_points()
    eb1 = _eb1()
    t11 = P3["C11"][0] - P3["F14_n10"][0]
    cases = {"G2' |t12| <= 1.5 max(|t10|, |t11|)": _made_up_p4(P3, t12=-1.6 * t11),
             "G8' |C12' - C12| <= 0.1 u": _made_up_p4(P3, dq12=5e-7),
             "G10 C11 and C11' reproduced": _made_up_p4(P3, repro=1e-10)}
    for guard, p4 in cases.items():
        r = d4.apply(P3, p4, c3, {"made up": True}, eb1)
        assert r["value"] is None and not r["guards"][guard], guard
        assert sum(not v for v in r["guards"].values()) == 1, r["guards"]
    r = d4.apply(P3, _made_up_p4(P3), c3, {"made up": False}, eb1)
    assert r["value"] is None and not r["guards"]["G5 every store consistent"]
    # a step just inside G2' passes; G6 then holds too
    r = d4.apply(P3, _made_up_p4(P3, t12=1.49 * t11), c3, {"made up": True}, eb1)
    assert r["value"] is not None
