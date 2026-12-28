"""W3c run 137: helium/checks/w3c/w3c3_dryrun.py, task W3c3's jobs on samples of their own ³Dᵉ bases (NOTES.md section
156). The sampling, the patches and their undoing, the record checks and the capture on made-up data; (slow) one drows
job and one reader through the command line's code, records in copies."""
import copy
import json
import os
import sys

import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_2p_channels as C  # noqa: E402
import he_2p_ver_lnk as vl  # noqa: E402
import he_2p_ver_pe_tail as tail  # noqa: E402
import he_2p_ver_pe_v as vpv  # noqa: E402
import w3c3_dryrun as D  # noqa: E402


def test_sample_keeps_order_and_takes_each_part():
    full = list(range(100))
    ref = list(range(80))
    out, own = D.sample(full, ref)
    assert out == sorted(out) and set(out) <= set(full)
    assert set(range(D.N_FRONT)) <= set(out) and set(full[-D.N_LAST:]) <= set(out)
    assert set(D.spread(full, D.N_SPREAD)) <= set(out) and set(D.spread(list(range(80, 100)), D.N_OWN)) <= set(out)
    assert own == sum(x >= 80 for x in out) and own >= D.N_OWN
    small, own = D.sample([3, 1, 2], [1])
    assert small == [3, 1, 2] and own == 2
    assert D.spread([5, 6], 4) == [5, 6] and D.spread(list(range(10)), 2) == [0, 5]


def test_sampled_patches_both_paths_and_puts_them_back(monkeypatch):
    calls = []

    def fake_chan(p_omega, sets, extra=0, steep=(), others=("3/5", "2")):
        calls.append(steep)
        return {"S": list(range(40)), "Pe": list(range(30)), "De": list(range(50))}

    def fake_de(p_omega, sets, extra, steep, adds, others=("3/5", "2")):
        return list(range(70))

    monkeypatch.setattr(C, "chan_for", fake_chan)
    monkeypatch.setattr(tail, "de_basis", fake_de)
    info = {}
    with D.sampled(list(range(45)), list(range(60)), info):
        ch = C.chan_for(4, (), 0, steep=("10", "20"))
        assert ch["S"] == list(range(40)) and ch["Pe"] == list(range(30))
        assert ch["De"] == D.sample(list(range(50)), list(range(45)))[0]
        de = tail.de_basis(4, (), 0, ("10",), [])
        assert de == D.sample(list(range(70)), list(range(60)))[0]
    assert C.chan_for is fake_chan and tail.de_basis is fake_de
    assert info[("drows", ("10", "20"))] == (len(ch["De"]), sum(x >= 45 for x in ch["De"]), 50)
    assert info[("build_de", ("10",))] == (len(de), sum(x >= 60 for x in de), 70)
    with pytest.raises(RuntimeError):
        with D.sampled([], [], {}):
            raise RuntimeError("inside")
    assert C.chan_for is fake_chan and tail.de_basis is fake_de


def test_record_copies_point_to_the_folder_and_are_put_back(tmp_path):
    old = (vl.OUT, tail.OUT)
    with D.record_copies(str(tmp_path)) as (lnk, tl):
        assert (vl.OUT, tail.OUT) == (lnk, tl) and os.path.dirname(lnk) == str(tmp_path) == os.path.dirname(tl)
        assert open(lnk, "rb").read() == open(old[0], "rb").read()
        assert open(tl, "rb").read() == open(old[1], "rb").read()
    assert (vl.OUT, tail.OUT) == old == D.OUTS
    with pytest.raises(ValueError):
        with D.record_copies(str(tmp_path)):
            raise ValueError("inside")
    assert (vl.OUT, tail.OUT) == old and C.chan_for is vpv.ORIGINAL


def _lnk():
    rec = {"E": "-2.1", "<P^2>": "4.5", "omega": 4, "sizes": {"Pe": 3}, "c_L": {"Pe": "1"}, "a_L": {"Pe": "2"},
           "rows": [{"k": k, "Pe": "0"} for k in ("0", "1", "10")]}
    return {"4 a": rec, "4 b": copy.deepcopy(rec), "2 a": copy.deepcopy(rec)}


def _merged(before, ladders=("a", "b"), n=7):
    after = copy.deepcopy(before)
    for lad in ladders:
        r = after[f"4 {lad}"]
        r["sizes"]["De"], r["c_L"]["De"], r["a_L"]["De"] = n, "3", "4"
        for e in r["rows"]:
            e["De"] = "5"
        r["seconds De"] = {"build": 1, "all": 2}
    return after


def test_check_lnk_on_made_up_records():
    before = _lnk()
    res = D.check_lnk(before, _merged(before), ladders=("a", "b"), sizes={"a": 7, "b": 7})
    assert all(res.values()) and len(res) == 10
    res = D.check_lnk(before, _merged(before), ladders=("a", "b"), sizes={"a": 7, "b": 8})
    assert res["4 a: De size the sample's"] and not res["4 b: De size the sample's"]
    after = _merged(before)
    after["4 a"]["rows"][1]["Pe"] = "9"
    assert not D.check_lnk(before, after, ladders=("a", "b"))["4 a: all else as stored"]
    after = _merged(before)
    del after["4 b"]["rows"][2]["De"]
    assert not D.check_lnk(before, after, ladders=("a", "b"))["4 b: De filled"]
    after = _merged(before)
    after["2 a"]["E"] = "-2.2"
    assert not D.check_lnk(before, after, ladders=("a", "b"))["other records unchanged"]
    after = _merged(before)
    after["4 c"] = {}
    assert not D.check_lnk(before, after, ladders=("a", "b"))["same record keys"]
    had = _merged(before, ladders=("a",))
    assert not D.check_lnk(had, _merged(had), ladders=("a", "b"))["4 a: had no De before"]
    assert D.check_lnk(before, before, ladders=("a", "z")) == {"same record keys": True, "4 a: De filled": False,
                                                               "4 a: had no De before": True,
                                                               "4 a: all else as stored": True, "4 z: present": False,
                                                               "other records unchanged": True}


def test_check_tail_on_made_up_records():
    before = {"Pe 4 r2xa base G12": {"rows": []}}
    rec = {"chan": "De", "grid": "KS+G12", "sizes": {"De": 21}, "rows": [{"k": str(i), "De": "1"} for i in range(52)]}
    after = {**copy.deepcopy(before), D.TAIL_KEY: rec}
    assert all(D.check_tail(before, after, size=21).values())
    assert not D.check_tail(before, after, size=22)["De size the sample's"]
    short = {**copy.deepcopy(before), D.TAIL_KEY: {**rec, "rows": rec["rows"][:51]}}
    assert not D.check_tail(before, short)["52 rows, each with De"]
    other = {**copy.deepcopy(after), "Pe 4 r2xa base G12": {"rows": [1]}}
    assert not D.check_tail(before, other)["other records unchanged"]
    assert not D.check_tail(after, after)["record new"]
    res = D.check_tail(before, before)
    assert not res["record new"] and not res["52 rows, each with De"] and not res["chan and grid"]
    assert res["other records unchanged"]
    assert D.TAIL_KEY == "De 4 r2xa set:5,3/5@4+set:5,2@4+set:5/4,2@4+set:5/2,2@4 G12"


def test_run_captures_output_and_reports_errors(tmp_path):
    log = str(tmp_path / "log.txt")

    def job(argv):
        print("row 1.2345", argv)
        print("warning", file=sys.stderr)

    ok, sec, err = D.run(job, ["x"], log)
    assert ok and err == "" and sec >= 0 and D.lines_of(log) == 2 and "row 1.2345" in open(log).read()

    def fails(argv):
        print("partial")
        raise AssertionError("another Phi")     # store_merged's message (a raise: pytest rewrites a bare assert's)

    ok, _, err = D.run(fails, [], log)
    assert not ok and err == "AssertionError: another Phi" and D.lines_of(log) == 1
    ok, _, err = D.run(lambda argv: sys.exit("usage"), [], log)
    assert not ok and err == "SystemExit: usage"


@pytest.mark.slow
def test_one_drows_job_and_its_reader_through_the_command_line():
    """drows 4 r2x on its sample and `fit 4 r2x` on the copy (about 15 s); the repository's files are untouched.
    W3c run 141: skipped once W3c3's own `drows 4 r2x` record is committed, since the dry run is for before it (its
    check "4 r2x: had no De before" is then False by design; NOTES.md section 160)."""
    if "De" in json.load(open(vl.OUT, encoding="utf-8"))["4 r2x"]["c_L"]:
        pytest.skip('task W3c3\'s records are committed ("4 r2x" holds De): the dry run is for before them')
    before = {p: open(p, "rb").read() for p in D.OUTS}
    lines = []
    ok = D.dry_run("1", ladders=("r2x",), build=False, readers=(D.READERS[3],), out=lines.append)
    assert ok, lines
    assert lines[-1] == "every job and reader ran and every check passed: True"
    assert any(line.startswith("  job drows r2x: ran True") for line in lines)
    assert any("4 r2x: De size the sample's True" in line for line in lines)
    assert {p: open(p, "rb").read() for p in D.OUTS} == before
    assert C.chan_for is vpv.ORIGINAL and (vl.OUT, tail.OUT) == D.OUTS


def test_main_prints_its_lines_at_the_end(monkeypatch, capsys):
    """W3c run 143 (NOTES.md section 162): main() prints the dry run's lines together at the end, so a run stopped
    before its end leaves no line, not an earlier one that ends in True."""
    def fake(workers, out):
        out("records: True")
        out("every job and reader ran and every check passed: True")
        return True
    monkeypatch.setattr(D, "dry_run", fake)
    assert D.main(["2"]) == 0
    assert capsys.readouterr().out == "records: True\nevery job and reader ran and every check passed: True\n"

    def stopped(workers, out):
        out("records: True")
        raise KeyboardInterrupt
    monkeypatch.setattr(D, "dry_run", stopped)
    with pytest.raises(KeyboardInterrupt):
        D.main(["2"])
    assert capsys.readouterr().out == ""
