"""W3c run 117: the row driver for P_ver's part of rule HE2P-E1's draft (helium/checks/w3c/he_el1p_rows.py; NOTES.md
section 133). Blind to the lead. Tiny omega_ch 2 bases only (never a basis of the rule), about 15 s; no value of E_L1."""
import json
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_el1p_pver as P  # noqa: E402
import he_el1p_rows as R  # noqa: E402


@pytest.fixture(scope="module")
def ph2():
    return P.phi(2)


@pytest.fixture(scope="module")
def chans():
    out = {}
    for L, och, lad, var, n in R.SMOKE:
        basis = (P.s_basis(och, lad, var) if L == "S" else P.basis_of(L, och, lad, var))[:n]
        out[L] = (basis, P.channel(L, och, lad, var, 1, basis=basis))
    return out


def test_nodes_and_guard_places():
    """P0, P1, P2 are G(12)'s 36 nodes, 12 per panel in increasing k; X adds he_2p_ver_lnk.KS (52 in all, the stored
    records' nodes); guard (a) sits at index 6 of each G(12) panel in 3S only, (e) at P2's largest k."""
    import he_2p_ver_pe_tail as vpt
    import he_el2
    g = R.nodes()
    assert [k for _, _, k in g] and len(g) == 36 and {k for _, _, k in g} == set(he_el2.weights())
    with mp.workdps(60):
        for p in ("P0", "P1", "P2"):
            ks = [mp.mpf(k) for q, _, k in g if q == p]
            assert len(ks) == 12 and ks == sorted(ks)
        assert sorted((k for _, _, k in R.nodes(R.PANELS)), key=mp.mpf) == vpt.nodes_all()
        js = {L: R.jobs(L, R.PANELS) for L in ("S", "Pe", "De")}
        a = [(p, i, float(k)) for p, i, k, f in js["S"] if "a" in f]
        e = [(p, i, float(k)) for p, i, k, f in js["Pe"] if "e" in f]
    assert [(p, i) for p, i, _ in a] == [("P0", 6), ("P1", 6), ("P2", 6)]
    assert [round(k, 2) for _, _, k in a] == [0.21, 13.34, 1334.24]
    assert len(e) == 1 and e[0][:2] == ("P2", 11) and 9584 < e[0][2] < 9585
    assert not any("a" in f for p, i, k, f in js["Pe"] + js["De"])
    with pytest.raises(ValueError):
        R.nodes(("P3",))


@pytest.mark.parametrize("L", ["S", "Pe", "De"])
def test_record_equals_pver_rows(chans, ph2, L):
    """On 2 workers the driver's record equals he_el1p_pver.rows's in every field it makes, to every digit (in 3S the
    pole's k0, alpha W_S/N, beta W_S/N and E_s too), on all 52 nodes."""
    _, ch = chans[L]
    rec = R.run_rows(ch, ph2, R.PANELS, workers=2)
    ref = P.rows(ch, ph2, [k for _, _, k in R.nodes(R.PANELS)])
    assert dict(R.same(rec, ref)) == {f: True for f, _ in R.same(rec, ref)}
    assert len(rec["rows"]) == 52 and rec["workers"] == 2


def test_guards_on_tiny_bases(chans, ph2):
    """Guard (a) (3S's plain solve minus the split) and (e) (certified minus approximate) are at the solves' rounding."""
    for L in ("S", "Pe", "De"):
        rec = R.run_rows(chans[L][1], ph2, ("P2",), workers=1)
        e = [r for r in rec["rows"] if "(e)" in r]
        assert len(e) == 1 and abs(float(e[0]["(e)"])) < 1e-60 and float(e[0]["(e) radius"]) < 1e-50
        a = [r for r in rec["rows"] if "(a)" in r]
        assert len(a) == (1 if L == "S" else 0)
        assert all(abs(float(r["(a)"])) < 1e-60 for r in a)


def test_one_worker_equals_two(chans, ph2):
    _, ch = chans["S"]
    r1, r2 = (R.run_rows(ch, ph2, ("P0",), workers=w) for w in (1, 2))
    assert R._timeless(r1["rows"]) == R._timeless(r2["rows"])


def test_build_by_panels_and_merge(chans, tmp_path):
    """Panel files from two builds merge into the record of one build over P0, P1, P2; merge refuses a panel in two
    files and a header that differs."""
    basis, _ = chans["Pe"]
    L, och, lad, var, _ = R.SMOKE[1]
    whole = R.build("t", L, och, lad, var, 2, (2,), out_dir=str(tmp_path / "w"), basis=basis, chan_workers=1)[2]
    d = tmp_path / "p"
    for pan in (("P0",), ("P1", "P2")):
        R.build("t", L, och, lad, var, 2, (2,), pan, out_dir=str(d), basis=basis, chan_workers=1)
    assert sorted(os.listdir(d)) == ["t_phi2_P0.json", "t_phi2_P1P2.json"]
    m = R.merge("t", 2, out_dir=str(d))
    assert R._timeless(m["rows"]) == R._timeless(whole["rows"]) and m["panels"] == ["P0", "P1", "P2"]
    assert all(m[f] == whole[f] for f in R.HEADER) and len(m["parts"]) == 2
    assert json.load(open(d / "t_phi2.json"))["rows"] == m["rows"]
    # a panel in two files
    rec = json.load(open(d / "t_phi2_P0.json"))
    json.dump(rec, open(d / "t_phi2_P0again.json", "w"))
    with pytest.raises(SystemExit):
        R.merge("t", 2, out_dir=str(d))
    os.remove(d / "t_phi2_P0again.json")
    # a header that differs
    rec["c_L"] = {"Pe": "1"}
    json.dump(rec, open(d / "t_phi2_P0.json", "w"))
    with pytest.raises(SystemExit):
        R.merge("t", 2, out_dir=str(d))
