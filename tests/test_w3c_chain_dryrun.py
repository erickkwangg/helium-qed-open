"""W3c run 136: the chain after the Spark on sample records (helium/checks/w3c/chain_dryrun.py, NOTES.md section 155).

Its pieces on made-up files: the two record replacements and he_elp's inputs restore what they replace, also after an
error; compare_he's reading of he_elp's printout of synthetic parts, through the script's `quantities_found`; and a
step that fails in its new process is reported with its error. The chain itself (minutes) is the script's run, whose
printout is chain_dryrun_output.txt. A few seconds.
"""
import json
import os
import sys

import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import chain_dryrun as cd  # noqa: E402
import he_el1p_rule as H  # noqa: E402
import he_el3p as R  # noqa: E402
import he_elp  # noqa: E402


def test_el1_records_reads_phi2_whatever_phi_is_asked_and_restores(tmp_path):
    for n in H.SETS:
        for part in ("pwf",) + tuple(f"ver{L}" for L in H.CH):
            (tmp_path / f"{n}_{part}_phi2.json").write_text(json.dumps({"set": n, "part": part}))
    orig = H.load
    with cd.el1_records(str(tmp_path)):
        assert H.load("C4", "verS", 7) == {"set": "C4", "part": "verS"} == H.load("C4", "verS", 6)
        pwf, pver = H.records_of("QL4", 7)          # value()'s path: records_of's default loader is load
        assert pwf["part"] == "pwf" and {L: pver[L]["part"] for L in H.CH} == {L: f"ver{L}" for L in H.CH}
        _, pver = H.records_of("M5", 6, ver_from={"S": "X5S"})
        assert pver["S"]["set"] == "X5S"
    assert H.load is orig
    with pytest.raises(FileNotFoundError):
        H.load("C4", "verS", 7, out_dir=str(tmp_path))  # restored: Phi(7)'s name, and there is none
    with pytest.raises(RuntimeError):
        with cd.el1_records(str(tmp_path)):
            raise RuntimeError("an error inside")
    assert H.load is orig


def test_el3_records_sets_and_restores_the_folder(tmp_path):
    old = R.ROWS
    with cd.el3_records(str(tmp_path)):
        assert R.ROWS == str(tmp_path)
        with pytest.raises(FileNotFoundError):
            R.load("r2_w7")
    assert R.ROWS == old
    with pytest.raises(RuntimeError):
        with cd.el3_records(str(tmp_path)):
            raise RuntimeError("an error inside")
    assert R.ROWS == old


def test_elp_inputs_read_the_printouts_and_the_sample_folders(tmp_path):
    (tmp_path / cd.PRINTOUTS["E_L1"]).write_text("a line\n")
    old_stored, old_folders = he_elp.stored, dict(he_elp.FOLDERS)
    with cd.elp_inputs("/tmp/f1", "/tmp/f3", str(tmp_path)):
        assert he_elp.stored(cd.PRINTOUTS["E_L1"]) == "a line\n"
        assert he_elp.stored(cd.PRINTOUTS["E_L3"]) is None      # not in the folder: never the repository's file
        assert he_elp.stored("he_el2p_output.txt") == old_stored("he_el2p_output.txt") is not None
        assert he_elp.FOLDERS == dict(old_folders, E_L1="/tmp/f1", E_L3="/tmp/f3")
    assert he_elp.stored is old_stored and he_elp.FOLDERS == old_folders
    with pytest.raises(RuntimeError):
        with cd.elp_inputs("/tmp/f1", "/tmp/f3", str(tmp_path)):
            raise RuntimeError("an error inside")
    assert he_elp.stored is old_stored and he_elp.FOLDERS == old_folders
    assert set(cd.PRINTOUTS.values()) == {he_elp.STORED["E_L1"], he_elp.STORED["E_L3"]}


def test_quantities_found_on_the_printout_of_synthetic_parts():
    import test_w3c_elp_rule as t
    out = he_elp.main(parts=t.fake_parts(), synthetic=True, show=False)
    text = "\n".join(out["lines"])
    assert text.startswith(cd.LABEL)
    got = cd.quantities_found(text)
    assert got["refused while labelled"] and got["as ours() needs"] and got["numbers"]
    assert len(got["found"]) == 5 and got["valid"] == 0           # gA fails on synthetic parts: none valid
    passing = text.replace("False (he_el", "True (he_el").replace("-> FAIL", "-> pass").replace(
        "all guards do NOT all pass: the value is exploratory", "all guards pass")
    assert cd.quantities_found(passing)["valid"] == 5


def test_a_failing_step_is_reported_with_its_error(tmp_path):
    empty = tmp_path / "empty"
    empty.mkdir()
    r = cd.run_step("el3", [str(empty)], str(tmp_path))       # he_el3p.helium() finds no record
    assert r["error"].startswith("exit 1") and "FileNotFoundError" in r["error"]
    assert (tmp_path / cd.PRINTOUTS["E_L3"]).exists()          # its printout went to the given folder only


def test_peak_gb_is_this_process_image_alone():
    g = cd.peak_gb()
    assert g is None or 0 < g < 50
