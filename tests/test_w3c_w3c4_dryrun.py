"""W3c run 134: the dry run of task W3c4's commands on samples of each set's own bases
(helium/checks/w3c/w3c4_dryrun.py; NOTES.md section 151). Never a rule row: Phi(2), sampled bases, files under a
temporary folder."""
import os
import sys

import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, os.path.abspath(HERE))

import he_el1p_rule as H  # noqa: E402
import w3c4_dryrun as D  # noqa: E402


def test_spread_takes_evenly_spaced_items():
    assert D.spread(list(range(10)), 4) == [0, 2, 5, 7]
    assert D.spread([1, 2], 4) == [1, 2]
    assert D.spread([], 3) == []


def test_sample_is_an_ordered_sub_list_with_the_front_and_the_new_functions():
    full = list(range(100))
    ref = list(range(0, 100, 2))            # the odd numbers are "not in C4's"
    out, own = D.sample(full, ref, 5)
    assert out == sorted(out) and set(out) <= set(full)
    assert out[:5] == [0, 1, 2, 3, 4]
    assert own == sum(x % 2 for x in out) and own >= D.N_OWN
    assert D.sample(full, full, 5)[1] == 0


def test_samples_hold_each_sets_own_kinds_of_functions():
    b, info = D.samples()
    full = {n: H.bases(n) for n in ("C4", "Q4", "QL4", "M5")}
    for n, d in info.items():
        for L, (size, own, nfull) in d.items():
            assert size == len(b[n][L]) < nfull
    for n in ("Q4", "QL4", "M5"):
        for L in H.CH:
            keys = [repr(f) for f in full[n][L]]
            pos = [keys.index(repr(f)) for f in b[n][L]]
            assert pos == sorted(pos) and pos[:D.N_FRONT[L]] == list(range(D.N_FRONT[L]))
    assert all(own == 0 for _, own, _ in info["C4"].values())
    for n in ("Q4", "QL4", "X4", "M5", "X5S") + H.STEEP_SETS:
        assert info[n]["S"][1] >= D.N_OWN          # every set but C4 changes 3S
    for n in ("Q4", "X4", "M5"):
        assert info[n]["Pe"][1] >= D.N_OWN and info[n]["De"][1] >= D.N_OWN
    for n in H.STEEP_SETS:
        assert info[n]["Pe"][1] == info[n]["De"][1] == 0


def test_patched_restores_the_rule_module(tmp_path):
    old_bases, old_out, old_sets = H.bases, H.OUT, {n: dict(s) for n, s in H.SETS.items()}
    with pytest.raises(RuntimeError):
        with D.patched({"C4": {"S": [], "Pe": [], "De": []}}, str(tmp_path)):
            assert H.OUT == str(tmp_path) and all(s["phis"] == (D.OMEGA_DRY,) for s in H.SETS.values())
            raise RuntimeError
    assert H.bases is old_bases and H.OUT == old_out and H.SETS == old_sets


def test_a_failing_command_is_reported_and_the_next_one_runs(tmp_path):
    """Two commands that he_el1p_rule refuses before any build (X5S takes M5's P_pwf; SM4 builds only 3S)."""
    rep = D.run_jobs([("X5S", "pwf", None), ("SM4", "ver", "Pe")], {}, str(tmp_path), 2)
    assert list(rep) == [("X5S", "pwf", None), ("SM4", "ver", "Pe")]
    assert "M5's P_pwf" in rep[("X5S", "pwf", None)]["error"] and "SystemExit" in rep[("SM4", "ver", "Pe")]["error"]
    assert D.files_written(str(tmp_path)) == []


@pytest.mark.slow
def test_two_jobs_run_on_their_own_sets_samples(tmp_path):
    """QL4's P_pwf (ladder r2xql, the 3Pe and 3De of r2xq) and X5S's 3S (omega 5 with the extra power) through
    he_el1p_rule.main, at Phi(2) on samples (about a minute)."""
    b, _ = D.samples(("QL4", "X5S"))
    rep = D.run_jobs([("QL4", "pwf", None), ("X5S", "ver", "S")], b, str(tmp_path), 2)
    assert D.files_written(str(tmp_path)) == ["QL4_pwf_phi2.json", "X5S_verS_phi2.json"]
    for job, r in rep.items():
        assert r["rows"] == 36 and r["on nodes"] and r["header fields"]
    assert rep[("QL4", "pwf", None)]["keys"] == D.full_size_keys("pwf")
    assert D.full_size_keys("verS") is None
