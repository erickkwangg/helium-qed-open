"""W3c run 110: rule HE2P-E3's set r2_w7 (ladder R2 at omega 7), begun in the sandbox one panel at a time with one worker
by the pushed row driver he_el3p_rows.py unchanged (NOTES.md section 126). These tests read the stored part files and the
channel bases' function lists only: no row value is read, no integral over k is formed and no value of E_L3 is made.
The merged file r2_w7.json exists only once all of r2_w7's panels are made in both groups (the driver's `merge`, in the
sandbox or on the DGX Spark, task W3c2); its per-set guards are then tested in test_w3c_el3p_rule.py, like every merged
set's."""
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
            if f.startswith("r2_w7_") and f.endswith(".json")}


def _bases(omega):
    import he_2p_channels as hc
    import he_2p_t0 as t0
    from states import STATE_SETUPS
    sets = STATE_SETUPS["2^3P"]["sets"]
    steep = ER.LADDERS["R2"]
    return {**t0.t_chan(omega, sets, steep=steep), **hc.chan_for(omega, sets, 0, steep=steep)}


def test_r2_w7_part_files_record_the_pushed_driver_by_panel():
    """Each part file was made by the driver for r2_w7 on the panels its name gives, with the sizes of the omega 7
    function lists (which contain every r2_w6 function, as sets), r2_w6's precision and route, and rows at exactly its
    panels' grid nodes; part files of one group cover disjoint panels, so the driver's merge can join them once all are
    made."""
    parts = _parts()
    assert "r2_w7_even_P1" in parts
    b6, b7 = _bases(6), _bases(7)
    for L in b6:
        assert len(b7[L]) > len(b6[L]) and len(set(b7[L])) == len(b7[L]) and set(b6[L]) <= set(b7[L])
    grid = R.grid()
    seen = {"odd": set(), "even": set()}
    for name, d in parts.items():
        g = d["group"]
        r6 = _load(f"r2_w6_{g}_P0")
        whole = tuple(d["panels"]) == ("P0", "P1", "P2")
        assert name == f"r2_w7_{g}" + ("" if whole else "_" + "".join(d["panels"]))
        assert set(d["panels"]) <= {"P0", "P1", "P2"}
        assert d["made_by"] == f"he_el3p_rows.py r2_w7 {g} (W3c)" and d["set"] == "r2_w7"
        assert (d["omega"], d["ladder"], d["steep"]) == (7, "R2", list(ER.LADDERS["R2"]))
        assert (d["prec"], d["route"]) == (r6["prec"], r6["route"])
        assert d["bases"] == {L: len(b7[L]) for L in r6["bases"]}
        assert sorted(r["k"] for r in d["rows"]) == sorted(ks for p, _, ks, _ in grid if p in d["panels"])
        assert all(r["panel"] in d["panels"] for r in d["rows"])
        assert not seen[g] & set(d["panels"])
        seen[g] |= set(d["panels"])
        assert ("Q_N(0) part" in d) == ("P0" in d["panels"])


def test_r2_w7_part_guards_inside_the_rule_limits():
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


def test_r2_w7_levels_lie_below_r2_w6s_and_parts_agree():
    """All part files hold one trial state, Phi(7), whose energy E lies below Phi(6)'s (its basis contains Phi(6)'s), and
    each deflated level E_L = E - k_L of the group's pole channel lies at or below r2_w6's, whose channel functions the
    omega 7 basis contains (the variational principle); part files of one group hold the same pole and A3_N part
    (compared, not printed)."""
    parts = _parts()
    with mp.workdps(60):
        assert len({d["E"] for d in parts.values()}) == 1 and len({d["N"] for d in parts.values()}) == 1
        for d in parts.values():
            r6 = _load(f"r2_w6_{d['group']}_P0")
            assert mp.mpf(d["E"]) < mp.mpf(r6["E"])
            for L, p in d["poles"].items():
                assert mp.mpf(d["E"]) - mp.mpf(p["k"]) <= mp.mpf(r6["E"]) - mp.mpf(r6["poles"][L]["k"])
        for g in ("odd", "even"):
            ds = [d for d in parts.values() if d["group"] == g]
            assert len({json.dumps(d["poles"], sort_keys=True) for d in ds}) <= 1
            assert len({d["A3_N part"] for d in ds}) <= 1
