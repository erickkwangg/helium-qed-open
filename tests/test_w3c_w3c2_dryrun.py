"""W3c run 135: helium/checks/w3c/w3c2_dryrun.py, task W3c2's jobs on samples of each set's own bases (NOTES.md
section 153). The sampling, the patch and its restoration, the part-file header check on made-up files and on the
stored folder, and (slow) r2_w7's three jobs on their samples, split as its record will be, then merged."""
import json
import os
import sys

import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import w3c2_dryrun as D  # noqa: E402


def test_spread_and_sample_on_integers():
    assert D.spread(list(range(3)), 4) == [0, 1, 2]
    assert D.spread(list(range(100)), 4) == [0, 25, 50, 75]
    full, ref = list(range(100)), list(range(60))
    out, own = D.sample(full, ref, 5)
    assert out == sorted(out) and set(out) <= set(full)
    assert set(range(5)) <= set(out) and {98, 99} <= set(out) and {25, 50, 75} <= set(out)
    assert own == sum(x >= 60 for x in out) and own >= D.N_OWN


def test_samples_hold_each_sets_own_functions():
    bases_of, info = D.samples(("r2_w6", "r2_w7", "half_w6"))
    for n in ("r2_w7", "half_w6"):
        omega, ladder = D.RR.SETS[n]
        full = D.full_bases(n)
        s = bases_of[(omega, tuple(D.RR.LADDERS[ladder]))]
        assert set(s) == set(full) == {"Fo", "Do", "Po", "S", "Pe", "De"}
        for L, v in s.items():
            keys = [D._key(f) for f in full[L]]
            idx = [keys.index(D._key(f)) for f in v]
            assert idx == sorted(idx) and idx[:D.N_FRONT[L]] == list(range(D.N_FRONT[L]))
            assert idx[-1] == len(keys) - 1
            assert info[n][L][1] > 0 and info[n][L][2] == len(full[L])
    assert all(own == 0 for _, own, _ in info["r2_w6"].values())


def test_patched_restores_after_an_error(tmp_path):
    old = (D.t0.t_chan, D.hc.chan_for, D.states.solve_state, D.RR.OUT, D.R.ROWS)
    with pytest.raises(RuntimeError):
        with D.patched({}, str(tmp_path)):
            assert D.RR.OUT == D.R.ROWS == str(tmp_path) and D.t0.t_chan is not old[0]
            raise RuntimeError("inside")
    assert (D.t0.t_chan, D.hc.chan_for, D.states.solve_state, D.RR.OUT, D.R.ROWS) == old


def _write(folder, name, d):
    with open(os.path.join(folder, name), "w", encoding="utf-8") as f:
        json.dump(d, f)


def test_parts_agree_on_made_up_files(tmp_path, monkeypatch):
    head = {"set": "x_w7", "omega": 7, "E": "-2.1", "N": "0.5", "poles": {"S": {"A": "1", "k": "0.04"}}}
    _write(tmp_path, "x_w7_even_P1.json", {**head, "panels": ["P1"], "rows": [1], "seconds": {"total": 3}})
    _write(tmp_path, "x_w7_even_P0P2.json", {**head, "panels": ["P0", "P2"], "rows": [2, 3], "Q_N(0) part": "1",
                                             "seconds": {"total": 9}})
    _write(tmp_path, "x_w7_odd.json", {**head, "panels": ["P0", "P1", "P2"], "rows": []})
    _write(tmp_path, "x_w70_even.json", {**head, "E": "9"})          # another set's file, not a part of x_w7
    assert D.parts_agree("x_w7", str(tmp_path)) == {"odd": (1, []), "even": (2, [])}
    _write(tmp_path, "x_w7_even_P1.json", {**head, "E": "-2.2", "panels": ["P1"], "rows": [1]})
    assert D.parts_agree("x_w7", str(tmp_path))["even"] == (2, ["E"])
    h = dict(head)
    del h["N"]
    h["poles"] = {"S": {"A": "1", "k": "0.05"}}
    _write(tmp_path, "x_w7_even_P1.json", {**h, "panels": ["P1"], "rows": [1]})
    assert D.parts_agree("x_w7", str(tmp_path))["even"] == (2, ["N", "poles"])
    monkeypatch.setattr(D.R, "ROWS", str(tmp_path))
    lines, same = D.parts_main("x_w7")
    assert same is False and "fields that differ: N, poles" in lines[2]
    os.remove(tmp_path / "x_w7_odd.json")
    _write(tmp_path, "x_w7_even_P1.json", {**head, "panels": ["P1"], "rows": [1]})
    lines, same = D.parts_main("x_w7")
    assert same is False and lines[1] == "  odd: no file"


def test_stored_part_files_agree():
    """The sets made in the sandbox: r2_w6 by panel (runs 108 and 109), r2_w5 and ext_w5 whole; r2_w7's even P1."""
    assert D.parts_agree("r2_w6", D.R.ROWS) == {"odd": (3, []), "even": (3, [])}
    for s in ("r2_w5", "ext_w5"):
        assert D.parts_agree(s, D.R.ROWS) == {"odd": (1, []), "even": (1, [])}
    assert D.parts_agree("r2_w7", D.R.ROWS)["even"][0] >= 1


@pytest.mark.slow
def test_r2_w7_split_as_its_record_on_samples(tmp_path):
    """r2_w7's odd group whole and its even group as P1 and P0,P2, on their samples (about 40 s), then merged."""
    bases_of, _ = D.samples(("r2_w7",))
    with D.patched(bases_of, str(tmp_path)):
        for g, p in (("odd", D.ALL), ("even", ("P1",)), ("even", ("P0", "P2"))):
            d, _ = D._run("r2_w7", g, p, 1)
            assert len(d["rows"]) == 12 * len(p) and ("Q_N(0) part" in d) == ("P0" in p)
        m = D.RR.merge("r2_w7")
        assert [r["k"] for r in m["rows"]] == [g[2] for g in D.R.grid()]
        assert D.parts_agree("r2_w7", str(tmp_path)) == {"odd": (1, []), "even": (2, [])}
        rows, poles, _ = D.R.load("r2_w7")
        assert len(rows) == 36 and len(poles) == 2
    assert sorted(os.listdir(tmp_path)) == ["r2_w7.json", "r2_w7_even_P0P2.json", "r2_w7_even_P1.json",
                                            "r2_w7_odd.json"]
