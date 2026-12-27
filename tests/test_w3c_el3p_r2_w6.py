"""W3c run 109: rule HE2P-E3's set r2_w6 (ladder R2 at omega 6), merged by the pushed row driver he_el3p_rows.py from the
six panel files of runs 108 and 109 (one panel per job, one worker; NOTES.md sections 124 and 125). r2_w6 is the first
set merged from panel files, so the driver's joining of panel files is tested here on synthetic files first. The tests
on the stored files read only their structure, bases, poles, constants and guard fields, comparing them without
printing: no row value of a real set is read, no integral over k is formed and no value of E_L3 is made. The per-set
guards of every merged file (indicator, (a), (e), pole positions) are tested in test_w3c_el3p_rule.py."""
import json
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_el3p as R  # noqa: E402
import he_el3p_rows as ER  # noqa: E402

GROUPS = ("odd", "even")
PANELS = ("P0", "P1", "P2")


def _load(name, folder=None):
    with open(os.path.join(folder or R.ROWS, f"{name}.json"), encoding="utf-8") as f:
        return json.load(f)


def _bases(omega):
    import he_2p_channels as hc
    import he_2p_t0 as t0
    from states import STATE_SETUPS
    sets = STATE_SETUPS["2^3P"]["sets"]
    steep = ER.LADDERS["R2"]
    return {**t0.t_chan(omega, sets, steep=steep), **hc.chan_for(omega, sets, 0, steep=steep)}


def _synthetic(group, panels):
    """A part file of the driver's layout for a made-up set 'tst', with made-up numbers (no state behind them)."""
    a, e = R.flagged()
    fa, fe = {(p, i) for p, i, _ in a}, {(p, i) for p, i, _ in e}
    sign = 1 if group == "odd" else -3
    rows = []
    for n, (p, i, ks, _) in enumerate(R.grid()):
        if p not in panels:
            continue
        r = {"panel": p, "i": i, "k": ks, "kR": mp.nstr(mp.mpf(sign * (n + 1)) / 7, 45),
             "kS": mp.nstr(mp.mpf(sign * (n + 2)) / 11, 45), "est": f"{(n % 5) + 1 + (group == 'even')}e-40"}
        if (p, i) in fa:
            r["(a)"] = f"{-sign}e-50"
        if (p, i) in fe:
            r["(e)"], r["(e) radius"] = f"{sign}e-60", "1e-55"
        rows.append(r)
    chans = ("Fo", "Do", "Po") if group == "odd" else ("S", "Pe", "De")
    d = {"rule": "HE2P-E3 (NOTES.md section 81)", "made_by": f"he_el3p_rows.py tst {group} (W3c)", "set": "tst",
         "group": group, "omega": 6, "ladder": "R2", "panels": list(panels),
         "bases": {L: 10 * (j + 1) + (group == "even") for j, L in enumerate(chans)}, "E": "-2.1", "N": "1.0",
         "A3_N part": mp.nstr(mp.mpf(sign) / 3, 45),
         "poles": {"Po": {"A": "1e-3", "k": "1e-9"}} if group == "odd" else {"S": {"A": "2e-3", "k": "0.04206"}},
         "rows": rows}
    if "P0" in panels:
        d["Q_N(0) part"] = mp.nstr(mp.mpf(sign) / 13, 45)
    return d


def _write(folder, name, d):
    with open(os.path.join(folder, f"{name}.json"), "w", encoding="utf-8") as f:
        json.dump(d, f)


def test_merge_joins_panel_files_as_whole_group_files(tmp_path, monkeypatch):
    """The driver's merge gives the same record from three panel files per group as from one whole file per group, and
    refuses a folder in which a group's rows would cover a node twice (a whole file beside a panel file)."""
    whole, split = tmp_path / "whole", tmp_path / "split"
    whole.mkdir()
    split.mkdir()
    with mp.workdps(50):
        for g in GROUPS:
            _write(whole, f"tst_{g}", _synthetic(g, PANELS))
            for p in PANELS:
                _write(split, f"tst_{g}_{p}", _synthetic(g, (p,)))
    monkeypatch.setattr(ER, "OUT", str(whole))
    m1 = ER.merge("tst")
    monkeypatch.setattr(ER, "OUT", str(split))
    m2 = ER.merge("tst")
    assert m1["parts"] == [f"he_el3p_rows.py tst {g} (W3c) P0,P1,P2" for g in GROUPS]
    assert m2["parts"] == [f"he_el3p_rows.py tst {g} (W3c) {p}" for g in GROUPS for p in PANELS]
    for key in ("set", "omega", "ladder", "bases", "poles", "A3_N", "Q_N(0)", "rows"):
        assert m1[key] == m2[key]
    assert len(m2["rows"]) == 36 and set(m2["bases"]) == {"Fo", "Do", "Po", "S", "Pe", "De"}
    assert sum(1 for r in m2["rows"] if "(a)" in r) == 3 and sum(1 for r in m2["rows"] if "(e)" in r) == 1
    with mp.workdps(50):
        n0 = next(n for n, r in enumerate(m2["rows"]) if "(e)" in r)
        assert abs(mp.mpf(m2["rows"][n0]["kR"]) - mp.mpf(-2 * (n0 + 1)) / 7) < mp.mpf("1e-40")
        assert abs(mp.mpf(m2["A3_N"]) - mp.mpf(-2) / 3) < mp.mpf("1e-38")
    _write(split, "tst_odd", _synthetic("odd", PANELS))
    with pytest.raises(AssertionError):
        ER.merge("tst")


@pytest.mark.skipif(not os.path.exists(os.path.join(R.ROWS, "r2_w6.json")), reason="r2_w6 not merged yet")
def test_r2_w6_merged_from_its_six_panel_files():
    """r2_w6.json was merged from exactly the six panel files of runs 108 and 109; its bases are the omega 6 function
    lists' sizes, its rows are at the rule's 36 nodes in order, and its poles, A3_N and Q_N(0) are those of the groups'
    P0 files, whose three panel files per group hold one trial state (compared without printing)."""
    m = _load("r2_w6")
    assert m["parts"] == [f"he_el3p_rows.py r2_w6 {g} (W3c) {p}" for g in GROUPS for p in PANELS]
    assert (m["set"], m["omega"], m["ladder"]) == ("r2_w6", 6, "R2")
    b6 = _bases(6)
    assert m["bases"] == {L: len(b6[L]) for L in b6}
    assert [(r["panel"], r["i"], r["k"]) for r in m["rows"]] == [(p, i, ks) for p, i, ks, _ in R.grid()]
    parts = {g: [_load(f"r2_w6_{g}_{p}") for p in PANELS] for g in GROUPS}
    for g, ds in parts.items():
        assert [d["panels"] for d in ds] == [[p] for p in PANELS]
        same = all(d[key] == ds[0][key] for d in ds for key in ("bases", "E", "N", "A3_N part", "poles", "steep"))
        assert same, f"the {g} panel files differ (values not printed)"
    assert parts["odd"][0]["E"] == parts["even"][0]["E"] and parts["odd"][0]["N"] == parts["even"][0]["N"]
    ok = m["poles"] == {**parts["odd"][0]["poles"], **parts["even"][0]["poles"]}
    with mp.workdps(50):
        for key in ("A3_N", "Q_N(0)"):
            s = mp.mpf(parts["odd"][0][f"{key} part"]) + mp.mpf(parts["even"][0][f"{key} part"])
            ok &= mp.nstr(s, 40) == m[key]
    assert ok, "the merged poles, A3_N or Q_N(0) differ from the parts' (values not printed)"


@pytest.mark.skipif(not os.path.exists(os.path.join(R.ROWS, "r2_w6.json")), reason="r2_w6 not merged yet")
def test_r2_w6_merged_guards_are_the_parts_guards():
    """At every node the merged indicator is the larger of the two groups' and the merged guards (a) and (e) are the sums
    of the groups' absolute values, at node 6 of each panel and at P2's node 0 (only guard fields are read)."""
    m = _load("r2_w6")
    byk = {}
    for g in GROUPS:
        for p in PANELS:
            for r in _load(f"r2_w6_{g}_{p}")["rows"]:
                byk.setdefault(r["k"], []).append(r)
    assert all(len(v) == 2 for v in byk.values()) and len(byk) == 36
    with mp.workdps(50):
        for r in m["rows"]:
            o, e = byk[r["k"]]
            assert mp.mpf(r["est"]) == max(mp.mpf(o["est"]), mp.mpf(e["est"]))
            for key in ("(a)", "(e)"):
                assert (key in r) == (key in o) == (key in e)
                if key in r:
                    assert abs(mp.mpf(r[key]) - abs(mp.mpf(o[key])) - abs(mp.mpf(e[key]))) <= mp.mpf(r[key]) * 1e-4
    assert [(r["panel"], r["i"]) for r in m["rows"] if "(a)" in r] == [(p, 6) for p in PANELS]
    assert [(r["panel"], r["i"]) for r in m["rows"] if "(e)" in r] == [("P2", 0)]
