"""W3c run 144: the Spark's aarch64 against the sandbox's x86-64 on samples (helium/checks/w3c/arch_check.py, NOTES.md
section 163).

The comparison on made-up records: leaves with "seconds" skipped at every level, the size of a difference as a power
of ten, two files and two folders compared field by field, C4's mixed sums through he_el1p_sum.check_inputs, and
r2_w7's mixed part files through w3c2_dryrun.parts_agree. No record of a rule is read. One slow test makes set C4's
four sample jobs at Phi(2) in a temporary folder (about 30 s) and compares the folder with itself. The runs under
emulation are the script's printouts (arch_check_*_output.txt).
"""
import json
import os
import shutil
import sys

import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import arch_check as ac  # noqa: E402


def _write(folder, name, data):
    os.makedirs(folder, exist_ok=True)
    with open(os.path.join(folder, name), "w", encoding="utf-8") as f:
        json.dump(data, f)


def _machine(folder, text="machine test"):
    os.makedirs(folder, exist_ok=True)
    with open(os.path.join(folder, "machine.txt"), "w", encoding="utf-8") as f:
        f.write(text + "\n")


def test_leaves_skip_seconds_at_every_level():
    rec = {"E": "1.5", "seconds": {"build": 3}, "seconds phi": 12.5, "secondsx": "kept",
           "rows": [{"k": "0.1", "kR": "2", "seconds": 1.0}, {"k": "0.2", "seconds rows": 4}]}
    got = dict(ac.leaves(rec))
    assert got == {"/E": "1.5", "/secondsx": "kept", "/rows[0]/k": "0.1", "/rows[0]/kR": "2", "/rows[1]/k": "0.2"}
    assert ac.timing("seconds") and ac.timing("seconds total") and not ac.timing("secondsx")
    assert ac.generic("/rows[12]/x[3]/y") == "/rows[*]/x[*]/y"


def test_rel_exponent_is_the_floor_of_log10_and_none_for_equal_or_non_numbers():
    assert ac.rel_exponent("1.25", "1.25") is None
    assert ac.rel_exponent("abc", "abd") is None
    assert ac.rel_exponent("2", "2.0002") == -5            # 9.999e-5
    assert ac.rel_exponent("1", "1.001") == -4             # 9.99e-4
    assert ac.rel_exponent("-3e-20", "-3.3e-20") == -2     # 0.0909...
    assert ac.rel_exponent(0, "0") is None
    import mpmath as mp
    dps = mp.mp.dps
    ac.rel_exponent("1", "2")
    assert mp.mp.dps == dps                                 # mpmath's working precision left as it was


def test_compare_files_counts_fields_and_names_the_ones_that_differ(tmp_path):
    a = {"E": "1.5", "seconds": 4, "rows": [{"k": "1", "kR": "2.5", "seconds": 1}, {"k": "2", "kR": "3.5"}]}
    b = json.loads(json.dumps(a))
    b["seconds"], b["rows"][0]["seconds"] = 99, 7          # times are not compared
    _write(tmp_path, "a.json", a)
    _write(tmp_path, "b.json", b)
    r = ac.compare_files(tmp_path / "a.json", tmp_path / "b.json")
    assert r == {"leaves": 5, "equal": 5, "only one side": 0, "differ": {}, "worst": None}
    b["rows"][1]["kR"], b["extra"] = "3.5000001", "x"
    _write(tmp_path, "b.json", b)
    r = ac.compare_files(tmp_path / "a.json", tmp_path / "b.json")
    assert r["leaves"] == 6 and r["equal"] == 4 and r["only one side"] == 1
    assert r["differ"] == {"/rows[*]/kR": 1} and r["worst"] == -8


def test_compare_folders_true_only_if_every_field_is_equal(tmp_path):
    a, b = tmp_path / "A", tmp_path / "B"
    rec = {"E": "1.5", "rows": [{"k": "1", "kR": "2.5"}]}
    for d in (a, b):
        _machine(d)
        _write(d, "x.json", rec)
    lines, ok = ac.compare(str(a), str(b))
    assert ok and lines[-1].endswith(": True") and "fields in all: 3, equal 3" in lines
    rec2 = json.loads(json.dumps(rec))
    rec2["rows"][0]["kR"] = "2.6"
    _write(b, "x.json", rec2)
    lines, ok = ac.compare(str(a), str(b))
    assert not ok and lines[-1].endswith(": False")
    assert any("differ: /rows[*]/kR (1)" in line for line in lines)
    assert not any("2.6" in line or "2.5" in line for line in lines)      # no value printed
    _write(b, "x.json", rec)
    _write(b, "y.json", rec)                                                # a file on one side only
    assert ac.compare(str(a), str(b))[1] is False


def _c4(folder, e="-2.1", p2="1.3e-1"):
    pver = {"chan": None, "omega_phi": 2, "E": e, "<P^2>": p2, "rows": []}
    for L in ("S", "Pe", "De"):
        rec = dict(pver, chan=L)
        if L == "S":
            rec.update({"k0": "0.5", "alpha W_S/N": "1", "beta W_S/N": "2"})
        _write(folder, f"C4_ver{L}_phi2.json", rec)
    parts = {u: "0" for u in ("B", "A", "Q")}
    _write(folder, "C4_pwf_phi2.json", {"omega": 2, "A1 direct": dict(parts, P2=p2), "residue": parts,
                                        "limit": parts, "rows": []})


def test_c4_mixes_pass_on_equal_strings_and_fail_where_a_string_differs(tmp_path):
    a, b = str(tmp_path / "A"), str(tmp_path / "B")
    assert ac.c4_mixes(a, b) is None        # no records yet
    _c4(a)
    assert ac.c4_mixes(a, b) is None        # only one folder holds them
    _c4(b)
    got = ac.c4_mixes(a, b)
    assert [p for _, p, _ in got] == [True, True]
    assert got[0][0] == "S from B, Pe from A, De from B, pwf from A"
    _c4(b, e="-2.1000000001")       # B's E differs: every mix that takes P_ver records from both folders fails
    got = ac.c4_mixes(a, b)
    assert [p for _, p, _ in got] == [False, False] and {err for _, _, err in got} == {"ValueError"}
    _c4(b, p2="1.3000001e-1")       # B's <P^2> differs in P_ver and P_pwf alike
    assert [p for _, p, _ in ac.c4_mixes(a, b)] == [False, False]
    shutil.rmtree(b)
    _c4(b)
    rec = json.load(open(os.path.join(b, "C4_pwf_phi2.json")))
    rec["A1 direct"]["P2"] = "1.31e-1"  # only B's P_pwf differs: the mix with P_pwf from B fails
    _write(b, "C4_pwf_phi2.json", rec)
    assert [p for _, p, _ in ac.c4_mixes(a, b)] == [True, False]


def test_r2_w7_mixes_name_the_header_fields_that_differ(tmp_path):
    a, b = str(tmp_path / "A"), str(tmp_path / "B")
    head = {"made_by": "he_el3p_rows.py r2_w7 even (W3c)", "E": "-2.1", "N": "1.0", "A3_N part": "0.3",
            "poles": {"S": {"A": "1", "k": "0.5"}}}
    for d in (a, b):
        _write(d, "r2_w7_even_P1.json", dict(head, panels=["P1"], rows=[{"k": "1"}], seconds={"total": 1}))
        _write(d, "r2_w7_even_P0P2.json", dict(head, panels=["P0", "P2"], rows=[], seconds={"total": 2},
                                                **{"Q_N(0) part": "4"}))
    got = ac.r2_w7_mixes(a, b)
    assert got == [("P1 from A, P0,P2 from B", 2, []), ("P1 from B, P0,P2 from A", 2, [])]
    rec = json.load(open(os.path.join(b, "r2_w7_even_P0P2.json")))
    rec["N"], rec["poles"]["S"]["k"] = "1.0000001", "0.6"
    _write(b, "r2_w7_even_P0P2.json", rec)
    got = ac.r2_w7_mixes(a, b)
    assert got[0] == ("P1 from A, P0,P2 from B", 2, ["N", "poles"]) and got[1][2] == []
    os.remove(os.path.join(b, "r2_w7_even_P1.json"))
    assert ac.r2_w7_mixes(a, b) is None


@pytest.mark.slow
def test_run_w3c4_makes_c4s_four_records_and_compares_equal_with_itself(tmp_path):
    out = str(tmp_path / "x")
    lines, ok = ac.run("w3c4", out, 2)
    assert ok and lines[-1].endswith("all ran: True")
    assert sorted(f for f in os.listdir(out) if f.endswith(".json")) == [
        "C4_pwf_phi2.json", "C4_verDe_phi2.json", "C4_verPe_phi2.json", "C4_verS_phi2.json"]
    lines, same = ac.compare(out, out)
    assert same and sum("check_inputs passed: True" in line for line in lines) == 2
