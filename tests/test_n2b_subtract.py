"""Tests for N2b: N1's complete retardation function at 1/Z^1 subtracted from the all-order data, R2's analysis
redone through R2's own functions (helium/derivation/n2b/n2b_subtract.py), and RV1's group-N test redone
(n2b_group_N.py). Exploratory (D-007); the numbers are estimates.

The scripts are re-run in subprocesses (they import R2's analysis, which reads the S5 CSV files); each takes a
few seconds."""
import json
import os
import re
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
N2B = os.path.join(ROOT, "helium", "derivation", "n2b")


def _strip(text):
    return [ln for ln in text.splitlines() if not ln.startswith("runtime")]


def _rerun(script, outname, tmp_path):
    committed = open(os.path.join(N2B, outname)).read()
    r = subprocess.run([sys.executable, os.path.join(N2B, script)], capture_output=True, text=True, timeout=600, cwd=ROOT)
    assert r.returncode == 0, r.stderr[-2000:]
    fresh = open(os.path.join(N2B, outname)).read()
    open(os.path.join(N2B, outname), "w").write(committed)      # leave the committed file as it was
    return committed, fresh


def test_subtract_output_regenerates(tmp_path):
    committed_json = open(os.path.join(N2B, "n2b_subtract.json")).read()
    committed, fresh = _rerun("n2b_subtract.py", "n2b_subtract_output.txt", tmp_path)
    open(os.path.join(N2B, "n2b_subtract.json"), "w").write(committed_json)
    assert _strip(committed) == _strip(fresh)


def test_group_N_output_regenerates(tmp_path):
    committed, fresh = _rerun("n2b_group_N.py", "n2b_group_N_output.txt", tmp_path)
    assert committed == fresh


def test_function_values():
    d = json.load(open(os.path.join(N2B, "n2b_subtract.json")))["dG"]
    # monotone, negative, and the exchange term enlarges the 2^3S value by 4-6%
    zs = [10, 12, 14, 16, 18, 20, 24, 28, 30, 32, 36, 40]
    for a, b in zip(zs[:-1], zs[1:]):
        assert d[str(b)]["S"] < d[str(a)]["S"] < 0 and d[str(b)]["P"] < d[str(a)]["P"] < 0
    for z in zs:
        v = d[str(z)]
        assert 0.035 < v["S"] / v["S_direct"] - 1 < 0.06
        assert abs(v["S_4pt"] - v["S"]) < 1e-6 and abs(v["P_4pt"] - v["P"]) < 1e-6
        # the Coulomb-transverse class is 6-7% of the function (RV1's mechanism carries the rest)
        assert 0.055 < 1 - v["S_rv1"] / v["S"] < 0.07 and 0.055 < 1 - v["P_rv1"] / v["P"] < 0.07
    assert abs(d["10"]["S"] - (-0.274590)) < 2e-6 and abs(d["40"]["P"] - (-0.427859)) < 2e-6


def test_r2_rerun_numbers_and_rules():
    r = json.load(open(os.path.join(N2B, "n2b_subtract.json")))["r2_rerun_lam1"]
    states = ("2^3S_1", "2^3P_0", "2^3P_2")
    # lam = 0 intercepts are R2's (RESULT.md: b0 = 2.5271, 1.5530, 1.2270)
    for s, b in zip(states, (2.5271, 1.5530, 1.2270)):
        assert abs(r[s]["b0_lam0"] - b) < 1e-4
    # lam = 1: D, U and the verdict follow R2's rule |D| <= U -> agree
    for s, dref in zip(states, (-0.0275, -0.0136, -0.0054)):
        x = r[s]
        assert abs(x["D"] - dref) < 2e-4
        assert abs(x["U"] - (x["u_data"] + x["u_coef"] + x["u_model"] + x["uT"])) < 1e-12
        assert x["u_model"] == max(x["u_model_twice_F2_F1"], x["u_model_spread"])
        assert x["verdict"] == ("agree" if abs(x["D"]) <= x["U"] else "in between")
        assert x["verdict"] == "agree"
        assert 1.0 < x["lam_D0"] < 1.15
    j = r["joint"]
    assert j["verdict"] == "agree" and j["outcome"] == "O6" and j["same_sign"]
    assert abs(j["D"] - sum(r[s]["D"] for s in states) / 3) < 1e-12
    assert r["X1"]["outcome"] == "O6"
    assert [r[s]["X2_consistent"] for s in states] == [False, True, True]


def test_group_N_2S_matches_N2():
    out = open(os.path.join(N2B, "n2b_group_N_output.txt")).read()
    m = re.search(r"T_N\(2\^3S\) = 0\.5424 .*?gives \+([0-9.]+); difference ([-+0-9.]+)", out)
    assert m, "comparison line missing"
    assert abs(float(m.group(1)) - 0.5418) < 2e-4 and abs(float(m.group(2))) < 0.0013    # within N2's u (P-047)
    m = re.search(r"2\^3S_1, group N.*?free lam: b0 \+ lam dG\s+b0 = \+([0-9.]+) \(([0-9.]+)\), lam = ([0-9.]+) \(([0-9.]+)\)",
                  out, re.S)
    assert m and abs(float(m.group(3)) - 1) < 2 * float(m.group(4))
