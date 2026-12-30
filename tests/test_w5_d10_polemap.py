"""Tests of helium/w5/d10_pole_map.py (W5 stage D10 part 5, step 0): the 1/eps poles of E_SE per block and source."""

import importlib.util
import json
import pathlib

import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"


def load_module():
    spec = importlib.util.spec_from_file_location("d10_pole_map", W5 / "d10_pole_map.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_rerun_reproduces_committed_files_and_leaves_d7_alone(tmp_path, monkeypatch):
    before = (W5 / "d7_sum.json").read_bytes()
    mod = load_module()
    monkeypatch.setattr(mod, "OUT_JSON", tmp_path / "m.json")
    monkeypatch.setattr(mod, "OUT_TXT", tmp_path / "m.txt")
    mod.main()
    assert (tmp_path / "m.json").read_text() == (W5 / "d10_pole_map.json").read_text()
    assert (tmp_path / "m.txt").read_text() == (W5 / "d10_pole_map_output.txt").read_text()
    assert (W5 / "d7_sum.json").read_bytes() == before


def test_checks_pass_and_cancellation_per_block():
    res = json.loads((W5 / "d10_pole_map.json").read_text())
    assert res["all_checks_pass"] and not res["pole_mismatches"]
    chim = sp.Symbol("chi_m1")
    for key, row in res["blocks"].items():
        tot = sp.expand(sum(sp.sympify(s["pole"], locals={"chi_m1": chim}) for s in row["sources"]))
        # every block's poles cancel once chi_m1 = -1/3 (stage D7)
        assert sp.expand(tot.subs(chim, sp.Rational(-1, 3))) == 0, key


def test_the_three_logarithmic_electron_electron_blocks():
    """q^2, P1.P2 and s1s2 q^2: E_L's ultraviolet pole against H_9's infrared pole, the rest pole-free (NOTES 35d)."""
    b = json.loads((W5 / "d10_pole_map.json").read_text())["blocks"]
    want = {"B: q^2": sp.Rational(8, 15), "B: P1.P2": sp.Rational(4, 3), "B: s1s2 q^2": sp.Rational(1, 9)}
    for key, p in want.items():
        poles = {s["source"]: sp.sympify(s["pole"]) for s in b[key]["sources"]}
        assert poles["E_L"] == p and poles["H_9"] == -p
        assert poles["H_1, H_4, H_7+H_8, H_14, H_15, H_16"] == 0


def test_dev_rows_inherit_the_poles_of_dev():
    """The four pi Z delta(r1) rows of A2's SE4 come from dEV, whose E_L and H_10 parts carry opposite poles."""
    res = json.loads((W5 / "d10_pole_map.json").read_text())
    dev = {s["source"]: sp.sympify(s["pole"]) for s in res["blocks"]["A: dEV"]["sources"]}
    assert dev == {"E_L": sp.Rational(-11, 15), "H_10": sp.Rational(11, 15), "H_11": 0}
    for row in ("pi Z delta(r1) E0", "pi Z delta(r1)/r2", "pi Z delta(r1) Z/r2", "pi Z delta(r1) p2^2"):
        assert f"A: {row}" in res["blocks_needing_R2"]
    assert not any(res["group_member_poles"].values())
