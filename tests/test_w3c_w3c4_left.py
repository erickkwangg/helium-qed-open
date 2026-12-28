"""W3c run 130: task W3c4's jobs left from the record file names (helium/checks/w3c/w3c4_left.py; NOTES.md section
147). Blind to the lead. It reads only file names: no row, no value. Under a second.

Most tests run on folders in tmp_path whose files hold no JSON at all, so they also show that the script never opens
a record. One test runs on the committed folder and checks only what later commits keep true."""
import os
import sys

import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_el1p_rule as rule  # noqa: E402
import w3c4_left as W  # noqa: E402

# the record folder as committed after W3c run 129 (the names only)
RUN129 = ["C4_verPe_phi6.json", "C4_verPe_phi7.json",
          "SC4_pwf_phi7.json", "SC4_pwf_phi7_P0P1.json", "SC4_pwf_phi7_P2.json",
          "SM4_pwf_phi7.json", "SM4_pwf_phi7_P0.json", "SM4_pwf_phi7_P1.json", "SM4_pwf_phi7_P2.json",
          "SP4_pwf_phi7.json", "SP4_pwf_phi7_P0P1.json", "SP4_pwf_phi7_P2.json",
          "X4_pwf_phi7_P0P1.json"]
PRINTOUTS129 = ["he_el1p_rule_C4_verPe_output.txt", "he_el1p_rule_SC4_pwf_P0P1_output.txt",
                "he_el1p_rule_SC4_pwf_P2_output.txt", "he_el1p_rule_SM4_pwf_P0_output.txt",
                "he_el1p_rule_SM4_pwf_P1_output.txt", "he_el1p_rule_SM4_pwf_P2_output.txt",
                "he_el1p_rule_SP4_pwf_P0P1_output.txt", "he_el1p_rule_SP4_pwf_P2_output.txt",
                "he_el1p_rule_X4_pwf_P0P1_output.txt"]


def folder(tmp_path, names, sub="rows"):
    d = tmp_path / sub
    d.mkdir(parents=True)
    for f in names:
        (d / f).write_text("not a record")
    return str(d)


def states(tmp_path, names, printouts=PRINTOUTS129, **kw):
    rows, lines = W.report(out_dir=folder(tmp_path, names), workers="4", precheck=True, show=False,
                           txt_dir=folder(tmp_path, printouts, "txt"), **kw)
    return {(n, p): (st, cmds) for n, p, st, cmds, _ in rows}, lines


def missing(tmp_path, names, printouts):
    rows, _ = W.report(out_dir=folder(tmp_path, names), precheck=True, show=False,
                       txt_dir=folder(tmp_path, printouts, "txt"))
    return {(n, p): lost for n, p, _, _, lost in rows if lost}


def test_empty_folder_is_the_25_commands(tmp_path):
    got, lines = states(tmp_path, [])
    assert len(got) == 25 == len(rule.jobs())
    assert all(st == "todo" for st, _ in got.values())
    want = [rule.command(n, p, L, "4") for n, p, L in rule.jobs()]
    assert [cmds[0].split(" > ")[0] for st, cmds in got.values()] == want
    assert got[("M5", "verDe")][1] == ["OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_rule.py ver M5 De 4 > "
                                      "helium/checks/w3c/he_el1p_rule_M5_verDe_output.txt"]
    assert "25 in all, 0 done, 25 left, 0 with a printout missing" in lines[0]


def test_the_folder_after_run_129(tmp_path):
    got, lines = states(tmp_path, RUN129)
    done = sorted(k for k, (st, _) in got.items() if st == "done")
    assert done == [("C4", "verPe"), ("SC4", "pwf"), ("SM4", "pwf"), ("SP4", "pwf")]
    assert got[("X4", "pwf")] == ("panels", [
        "OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_rule.py pwf X4 4 P2 > "
        "helium/checks/w3c/he_el1p_rule_X4_pwf_P2_output.txt",
        "python helium/checks/w3c/he_el1p_rule.py merge X4 pwf 7"])
    assert sum(st == "todo" for st, _ in got.values()) == 20
    assert "25 in all, 4 done, 21 left, 0 with a printout missing" in lines[0]


def test_printouts(tmp_path):
    assert missing(tmp_path / "a", RUN129, PRINTOUTS129) == {}
    assert missing(tmp_path / "b", RUN129, PRINTOUTS129[:-1]) == {("X4", "pwf"): [
        "he_el1p_rule_X4_pwf_P0P1_output.txt"]}
    names = ["M5_pwf_phi6_P0P1P2X.json", "M5_pwf_phi7_P0P1P2X.json", "Q4_verS_phi7.json"]   # two unsplit jobs
    assert missing(tmp_path / "c", names, []) == {("M5", "pwf"): ["he_el1p_rule_M5_pwf_output.txt"],
                                                  ("Q4", "verS"): ["he_el1p_rule_Q4_verS_output.txt"]}


def test_merge_and_m5_names(tmp_path):
    names = RUN129 + ["X4_pwf_phi7_P2.json",                                    # X4's panels all there
                      "M5_pwf_phi6_P0P1P2X.json", "M5_pwf_phi7_P0P1P2X.json",   # M5 unsplit: load takes these
                      "M5_verS_phi6_P0.json", "M5_verS_phi6_P1P2.json",         # M5's 3S by panel, X left
                      "M5_verS_phi7_P0.json", "M5_verS_phi7_P1P2.json"]
    got, _ = states(tmp_path, names)
    assert got[("X4", "pwf")] == ("merge", ["python helium/checks/w3c/he_el1p_rule.py merge X4 pwf 7"])
    assert got[("M5", "pwf")] == ("done", [])
    st, cmds = got[("M5", "verS")]
    assert st == "panels"
    assert cmds == ["OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_rule.py ver M5 S 4 X > "
                    "helium/checks/w3c/he_el1p_rule_M5_verS_X_output.txt",
                    "python helium/checks/w3c/he_el1p_rule.py merge M5 verS 6",
                    "python helium/checks/w3c/he_el1p_rule.py merge M5 verS 7"]


@pytest.mark.parametrize("names", [
    ["X4_pwf_phi7_P0P1.json", "X4_pwf_phi7_P1.json"],                 # a panel in two files
    ["X4_pwf_phi7_P0P1.json", "X4_pwf_phi7_old.json"],                # a name merge would take but not this script
    ["X4_pwf_phi7_P0P1X.json"],                                       # a panel that is not the set's
    ["C4_verS_phi6.json"],                                            # one Phi done, the other not
    ["C4_verS_phi6_P0.json", "C4_verS_phi7_P1.json"],                 # the Phis lack different panels
])
def test_check_by_hand(tmp_path, names):
    got, lines = states(tmp_path, names)
    bad = [k for k, (st, _) in got.items() if st == "check by hand"]
    assert len(bad) == 1 and got[bad[0]][1] == []
    assert any(line.startswith("    note: ") for line in lines)


def test_check_passes_when_all_are_done(tmp_path, monkeypatch):
    every = [f"{n}_{W.part_of(p, L)}_phi{om}.json" for n, p, L in rule.jobs() for om in rule.SETS[n]["phis"]]
    outs = [f"he_el1p_rule_{n}_{W.part_of(p, L)}_output.txt" for n, p, L in rule.jobs()]
    full, txt = folder(tmp_path, every), folder(tmp_path, outs, "txt")
    rows, lines = W.report(out_dir=full, precheck=False, show=False, txt_dir=txt)
    assert all(r[2] == "done" and not r[4] for r in rows) and len(lines) == 1 + 25  # no pre-check line: none left
    real = W.report
    monkeypatch.setattr(W, "report", lambda workers: real(out_dir=full, workers=workers, show=False, txt_dir=txt))
    W.main(["--check"])                                                     # all done: no exit
    os.remove(os.path.join(txt, outs[3]))
    with pytest.raises(SystemExit) as e:                                    # all done, one printout missing
        W.main(["--check"])
    assert e.value.code == 1


def test_check_exits_when_jobs_are_left(tmp_path, monkeypatch):
    d = folder(tmp_path, RUN129)
    real = W.report
    monkeypatch.setattr(W, "report", lambda workers: real(out_dir=d, workers=workers, precheck=False, show=False))
    with pytest.raises(SystemExit) as e:
        W.main(["--check", "3"])
    assert e.value.code == 1
    rows, lines = real(out_dir=d, precheck=False, show=False)
    assert lines[1].startswith("on the DGX Spark, first the pre-check") and W.PRECHECK in lines[1]
    assert W.DRYRUN in lines[1] and "w3c4_dryrun.py" in W.DRYRUN     # W3c run 134


def test_committed_folder():
    """Only what later commits keep: 25 jobs, the four done in runs 124 to 129 stay done, nothing to check by hand."""
    rows, _ = W.report(show=False)
    got = {(n, p): st for n, p, st, _, _ in rows}
    assert len(got) == 25
    assert all(got[k] == "done" for k in [("C4", "verPe"), ("SC4", "pwf"), ("SM4", "pwf"), ("SP4", "pwf")])
    assert "check by hand" not in got.values()
