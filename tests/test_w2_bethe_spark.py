"""Tests for task R3a's driver, helium/w2/bethe_family_spark.py (written in run 11 of R3; NOTES.md section 17):
the runs it lists are the basis family and the rule of its docstring, and its commands are the options of
run_bethe_log.py. Nothing heavy is run here: the runs themselves need the DGX Spark.
"""
import json
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W2 = ROOT / "helium" / "w2"
sys.path.insert(0, str(W2))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))

import bethe_family_spark as spark  # noqa: E402


def test_the_runs_are_the_steps_the_rule_names():
    """One final basis F (B = 5, C = 2, Omega_x = 8, Omega_S = 12); at 14 rungs one run per step of the rule
    (B 4 -> 5; C 0 -> 1 -> 2; Omega_x 6 -> 7 -> 8; Omega_S 12 -> 14); F with 18 and 22 rungs."""
    assert spark.FINAL == {"steps": 14, "bmax": 5, "c": 2, "omega_x": 8, "omega_s": 12}
    assert list(spark.RUNS) == ["F14", "B4", "C1", "C0", "X7", "X6", "S14", "F18", "F22"]
    assert spark.parameters("F14") == spark.FINAL
    differs = {name: {k: v for k, v in spark.parameters(name).items() if v != spark.FINAL[k]} for name in spark.RUNS}
    assert differs == {"F14": {}, "B4": {"bmax": 4}, "C1": {"c": 1}, "C0": {"c": 0}, "X7": {"omega_x": 7},
                       "X6": {"omega_x": 6}, "S14": {"omega_s": 14}, "F18": {"steps": 18}, "F22": {"steps": 22}}
    # the pairs whose J(k) is compared: the same S state, and the smaller basis differs in one parameter, downwards
    for small, large in spark.NESTED:
        a, b = spark.parameters(small), spark.parameters(large)
        assert a["omega_s"] == b["omega_s"] and all(a[k] <= b[k] for k in a) and sum(a[k] != b[k] for k in a) == 1
    # every run except the one with another S state is in a pair
    assert {n for pair in spark.NESTED for n in pair} == set(spark.RUNS) - {"S14"}


def test_sizes_and_commands():
    sizes = {name: spark.basis_size(name) for name in ("C0", "F14", "F22")}
    assert sizes == {"C0": 1796, "F14": 3005, "F22": 3725}            # the sizes given in NOTES.md 17 and TASKS.md
    option = lambda cmd, key: cmd[cmd.index(key) + 1]
    cmd = spark.command("C1", "DIR", workers=3, size=2399)
    assert cmd[1].endswith("run_bethe_log.py") and option(cmd, "--case") == "helium"
    expected = {"--steps": "14", "--ratio": "2", "--omega-s": "12", "--omega-sec": "3", "--omega-bulk": "4",
                "--prec": "512", "--solver": "lanczos", "--product-from": "0", "--amax": "4", "--bmax": "5",
                "--cmax": "0", "--common-ladder": "1/2", "--spectators": "4/5,5/2,4",
                "--extra-sets": "4,4,8;5/2,4/5,8;4/5,5/2,8", "--workers": "3", "--cmax-low": "1", "--low-below": "64"}
    assert {k: option(cmd, k) for k in expected} == expected
    assert option(cmd, "--out") == str(pathlib.Path("DIR") / "C1.json")
    assert option(cmd, "--dump-tridiagonal") == str(pathlib.Path("DIR") / "tri_C1.json")
    # C = 0 is the option --cmax 0 alone; the long ladders take 640 bits; Omega_x and Omega_S reach the command
    assert "--cmax-low" not in spark.command("C0", "DIR", size=1796)
    assert option(spark.command("F22", "DIR", size=3725), "--prec") == "640"
    assert option(spark.command("F22", "DIR", size=3725), "--steps") == "22"
    assert option(spark.command("X6", "DIR", size=2783), "--extra-sets") == "4,4,6;5/2,4/5,6;4/5,5/2,6"
    assert option(spark.command("S14", "DIR", size=3005), "--omega-s") == "14"
    # the options exist in run_bethe_log.py (its parser is built inside main, so the source is read)
    source = (W2 / "run_bethe_log.py").read_text()
    assert all(f'"{key}"' in source for key in list(expected) + ["--out", "--dump-tridiagonal"])


@pytest.mark.slow
def test_a_tiny_family_runs_from_end_to_end(monkeypatch, tmp_path):
    """The driver's own code path (run, then analyse) on a family small enough for the sandbox: two rungs, b <= 1,
    Omega_x = 2, Omega_S = 8, with c <= 1 and c = 0. It checks that the commands run, that the files have the
    names the analysis expects, and that the analysis writes its three kinds of tables. The numbers mean nothing."""
    monkeypatch.setattr(spark, "FINAL", {"steps": 2, "bmax": 1, "c": 1, "omega_x": 2, "omega_s": 8})
    monkeypatch.setattr(spark, "RUNS", {"F14": {}, "C0": {"c": 0}})
    monkeypatch.setattr(spark, "NESTED", (("C0", "F14"),))
    out = tmp_path / "tables"
    out.mkdir()
    monkeypatch.setattr(spark, "OUT", out)
    runs = tmp_path / "runs"
    runs.mkdir()
    assert spark.basis_size("C0") < spark.basis_size("F14") < 400
    for name in ("C0", "F14"):
        assert spark.run(name, runs) == (name, "done"), (runs / f"{name}.log").read_text()[-2000:]
        assert spark.run(name, runs) == (name, "already there")
    spark.analyse(runs)
    rows = {r["name"]: r for r in json.loads((out / "bethe_family_spark_runs.json").read_text())["rows"]}
    assert rows["C0"]["n_p"] == spark.basis_size("C0") and rows["F14"]["n_p"] == spark.basis_size("F14")
    assert rows["F14"]["cmax_low"] == 1 and "cmax_low" not in rows["C0"] and rows["F14"]["prec"] == 512
    assert all(abs(r["checks"]["trace_rel"]) < 1e-30 for r in rows.values())            # the rule's third check
    top = json.loads((out / "bethe_family_spark_top.json").read_text())["rows"]
    assert {(r["name"], r["K"]) for r in top} == {(n, k) for n in ("F14", "C0")
                                                   for k in ("1.0e+4", "1.0e+5", "1.0e+6", "1.0e+7", "1.0e+8", "1.0e+9")}
    assert (out / "bethe_family_spark_top.txt").exists()
    assert (out / "bethe_family_spark_J_C0__F14.json").exists() and (out / "bethe_family_spark_J_C0__F14.txt").exists()
