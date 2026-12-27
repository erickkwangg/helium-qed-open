"""W3c run 108: rule HE2P-E3's set r2_w6 (ladder R2 at omega 6), made in the sandbox one panel at a time with one worker
by the pushed row driver he_el3p_rows.py unchanged (NOTES.md section 124). These tests read the stored part files and the
channel bases' function lists only: no row value is read, no integral over k is formed and no value of E_L3 is made.
The merged file r2_w6.json exists only once all of r2_w6's panels are made in both groups (the driver's `merge`); its
per-set guards are then tested in test_w3c_el3p_rule.py, like every merged set's."""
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


def _parts():
    return {f[:-5]: _load(f[:-5]) for f in sorted(os.listdir(R.ROWS))
            if f.startswith("r2_w6_") and f.endswith(".json")}


def _bases(omega):
    import he_2p_channels as hc
    import he_2p_t0 as t0
    from states import STATE_SETUPS
    sets = STATE_SETUPS["2^3P"]["sets"]
    steep = ER.LADDERS["R2"]
    return {**t0.t_chan(omega, sets, steep=steep), **hc.chan_for(omega, sets, 0, steep=steep)}


def test_r2_w6_part_files_record_the_pushed_driver_by_panel():
    """Each part file was made by the driver for r2_w6 on the panels its name gives, with the sizes of the omega 6
    function lists (which contain every r2_w5 function), r2_w5's precision and route, and rows at exactly its panels'
    grid nodes; part files of one group cover disjoint panels, so the driver's merge can join them once all are made."""
    parts = _parts()
    assert "r2_w6_even_P0" in parts
    b5, b6 = _bases(5), _bases(6)
    for L in b5:
        assert len(b6[L]) > len(b5[L]) and all(any(f == g for g in b6[L]) for f in b5[L])
    grid = R.grid()
    seen = {"odd": set(), "even": set()}
    for name, d in parts.items():
        g = d["group"]
        r5 = _load(f"r2_w5_{g}")
        whole = tuple(d["panels"]) == ("P0", "P1", "P2")
        assert name == f"r2_w6_{g}" + ("" if whole else "_" + "".join(d["panels"]))
        assert set(d["panels"]) <= {"P0", "P1", "P2"}
        assert d["made_by"] == f"he_el3p_rows.py r2_w6 {g} (W3c)" and d["set"] == "r2_w6"
        assert (d["omega"], d["ladder"], d["steep"]) == (6, "R2", list(ER.LADDERS["R2"]))
        assert (d["prec"], d["route"]) == (r5["prec"], r5["route"])
        assert d["bases"] == {L: len(b6[L]) for L in r5["bases"]}
        assert sorted(r["k"] for r in d["rows"]) == sorted(ks for p, _, ks, _ in grid if p in d["panels"])
        assert all(r["panel"] in d["panels"] for r in d["rows"])
        assert not seen[g] & set(d["panels"])
        seen[g] |= set(d["panels"])
        assert ("Q_N(0) part" in d) == ("P0" in d["panels"])


def test_r2_w6_part_guards_inside_the_rule_limits():
    """Per row the fast route's indicator is below g4's limit; guard (a) sits at node 6 of each panel made and guard (e)
    at P2's node 0 if P2 is made, both below g4's limits; the group's pole lies inside g5's window."""
    for d in _parts().values():
        rows = d["rows"]
        assert all(mp.mpf(r["est"]) < mp.mpf(R.GUARD_EST) for r in rows)
        a = [r for r in rows if "(a)" in r]
        e = [r for r in rows if "(e)" in r]
        assert sorted(r["panel"] for r in a) == sorted(d["panels"]) and all(r["i"] == 6 for r in a)
        assert [(r["panel"], r["i"]) for r in e] == ([("P2", 0)] if "P2" in d["panels"] else [])
        assert all(abs(mp.mpf(r["(a)"])) < mp.mpf(R.GUARD_A) for r in a)
        assert all(abs(mp.mpf(r["(e)"])) < mp.mpf(R.GUARD_E) for r in e)
        if d["group"] == "even":
            assert set(d["poles"]) == {"S"} and mp.mpf("0.0420") < mp.mpf(d["poles"]["S"]["k"]) < mp.mpf("0.0421")
        else:
            assert set(d["poles"]) == {"Po"} and abs(mp.mpf(d["poles"]["Po"]["k"])) < mp.mpf("1e-4")


def test_r2_w6_levels_lie_below_r2_w5s():
    """All part files hold one trial state, Phi(6), whose energy E lies below Phi(5)'s (its basis contains Phi(5)'s), and
    each deflated level E_L = E - k_L of the group's pole channel lies at or below r2_w5's, whose channel functions the
    omega 6 basis contains (the variational principle; compared, not printed)."""
    parts = _parts()
    with mp.workdps(60):
        E = {d["E"] for d in parts.values()}
        N = {d["N"] for d in parts.values()}
        assert len(E) == 1 and len(N) == 1
        for d in parts.values():
            r5 = _load(f"r2_w5_{d['group']}")
            assert mp.mpf(d["E"]) < mp.mpf(r5["E"])
            for L, p in d["poles"].items():
                assert mp.mpf(d["E"]) - mp.mpf(p["k"]) <= mp.mpf(r5["E"]) - mp.mpf(r5["poles"][L]["k"])
