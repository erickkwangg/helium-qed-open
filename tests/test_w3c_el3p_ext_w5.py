"""W3c run 107: rule HE2P-E3's rows for its set ext_w5 (ladder R2 + 81 920 + 163 840 at omega 5), made in the sandbox
with the pushed row driver he_el3p_rows.py unchanged (NOTES.md section 123). These tests read the stored files and the
channel bases' function lists only: no row value is read, no integral over k is formed and no value of E_L3 is made.
The per-set guards of every merged file (indicator, (a), (e), pole positions) are tested in test_w3c_el3p_rule.py."""
import json
import os
import sys

import mpmath as mp

HERE = os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_el3p as R  # noqa: E402
import he_el3p_rows as ER  # noqa: E402


def _load(name):
    with open(os.path.join(R.ROWS, f"{name}.json"), encoding="utf-8") as f:
        return json.load(f)


def _bases(ladder):
    import he_2p_channels as hc
    import he_2p_t0 as t0
    from states import STATE_SETUPS
    sets = STATE_SETUPS["2^3P"]["sets"]
    steep = ER.LADDERS[ladder]
    return {**t0.t_chan(5, sets, steep=steep), **hc.chan_for(5, sets, 0, steep=steep)}


def test_ext_w5_bases_contain_r2_w5_bases():
    """Each channel basis of ext_w5 starts with r2_w5's functions in the same order (the two extra rungs are appended),
    and the stored sizes are those of the function lists."""
    r, x = _bases("R2"), _bases("EXT")
    stored = _load("ext_w5")["bases"]
    assert set(stored) == set(x) == {"S", "Pe", "De", "Po", "Do", "Fo"}
    for L in r:
        assert list(x[L][:len(r[L])]) == list(r[L]) and len(x[L]) > len(r[L])
        assert stored[L] == len(x[L])
    assert _load("r2_w5")["bases"] == {L: len(b) for L, b in r.items()}


def test_ext_w5_files_record_the_pushed_driver_on_the_same_state():
    """Both groups were made by the driver for ext_w5 on all three panels, with the same trial state as r2_w5's (its
    energy E and normalization N stored to 60 digits agree exactly)."""
    m = _load("ext_w5")
    assert sorted(m["parts"]) == [f"he_el3p_rows.py ext_w5 {g} (W3c) P0,P1,P2" for g in ("even", "odd")]
    for g in ("even", "odd"):
        d, r = _load(f"ext_w5_{g}"), _load(f"r2_w5_{g}")
        assert d["steep"] == list(ER.LADDERS["EXT"]) == r["steep"] + ["81920", "163840"]
        assert (d["omega"], d["prec"], d["route"]) == (r["omega"], r["prec"], r["route"])
        assert d["E"] == r["E"] and d["N"] == r["N"]


def test_levels_move_the_variational_way():
    """On the larger nested basis each deflated level lies lower, so k_L = E - E_L grows, by little: the 2³S level of
    the ³S channel (k_s) and the ³Pᵒ channel's own level (k_p)."""
    with mp.workdps(50):
        x, r = _load("ext_w5")["poles"], _load("r2_w5")["poles"]
        for L in ("S", "Po"):
            dk = mp.mpf(x[L]["k"]) - mp.mpf(r[L]["k"])
            assert 0 < dk < mp.mpf("1e-6")
