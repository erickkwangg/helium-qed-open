"""W3c run 118: the row driver for P_pwf's part of rule HE2P-E1's draft (helium/checks/w3c/he_el1p_pwf_rows.py;
NOTES.md section 134). Blind to the lead. Tiny omega 2 bases only (he_el1p_pwf.tiny_bases, never a basis of the rule);
Phi(2)'s build alone takes about 20 s, so the file is slow. No value of E_L1."""
import json
import os
import sys

import mpmath as mp
import pytest

pytestmark = pytest.mark.slow

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_el1p_pwf as F  # noqa: E402
import he_el1p_pwf_rows as W  # noqa: E402
import he_el1p_rows as R  # noqa: E402


@pytest.fixture(scope="module")
def setup():
    bases = F.tiny_bases(2, "r4")
    ch = F.channel(2, "r4", bases=bases)
    ph = F.phi(2)
    at = F.attach(ch, ph)
    return bases, ch, ph, at


def test_guard_places():
    """Guard (a) at index 6 of each G(12) panel, (e) at P2's largest k; none in X."""
    js = W.jobs(R.PANELS)
    a = [(p, i) for p, i, k, f in js if "a" in f]
    e = [(p, i, float(k)) for p, i, k, f in js if "e" in f]
    assert a == [("P0", 6), ("P1", 6), ("P2", 6)]
    assert len(e) == 1 and e[0][:2] == ("P2", 11) and 9584 < e[0][2] < 9585
    assert len(js) == 52 and not any(f for p, i, k, f in js if p == "X")


def test_record_equals_pwf_rows(setup):
    """On 2 workers the driver's record equals he_el1p_pwf.rows's in every field it makes, to every digit, on all 52
    nodes, check (a) at guard (a)'s first node too; the smooth rows are the full rows minus residue/(k0 - k)."""
    bases, ch, ph, at = setup
    rec = W.run_rows(ch, ph, R.PANELS, workers=2, at=at)
    a_k = [r["k"] for r in rec["rows"] if "(a)" in r]
    ref = F.rows(ch, ph, [k for _, _, k in R.nodes(R.PANELS)], check_k=a_k[0], at=at)
    res = W.same(rec, ref)
    assert dict(res) == {f: True for f, _ in res}
    assert len(rec["rows"]) == 52 and rec["workers"] == 2
    with mp.workdps(30):
        k0 = mp.mpf(rec["k0"])
        for r in rec["rows"]:
            for u in W.PARTS:
                pole = mp.mpf(rec["residue"][u]) / (k0 - mp.mpf(r["k"]))
                assert abs(mp.mpf(r[u]) - pole - mp.mpf(r[f"{u} smooth"])) <= mp.mpf("1e-14") * (1 + abs(pole))


def test_guards_and_one_worker(setup):
    """Guards (a) and (e) at the solves' rounding; one worker gives the rows of two."""
    bases, ch, ph, at = setup
    r1 = W.run_rows(ch, ph, ("P2",), workers=1, at=at)
    r2 = W.run_rows(ch, ph, ("P2",), workers=2, at=at)
    assert R._timeless(r1["rows"]) == R._timeless(r2["rows"])
    e = [r for r in r1["rows"] if "(e)" in r]
    assert len(e) == 1 and all(abs(float(v)) < 1e-60 for v in e[0]["(e)"].values())
    assert float(e[0]["(e) radius"]) < 1e-50
    a = [r for r in r1["rows"] if "(a)" in r]
    assert len(a) == 1 and all(abs(float(v)) < 1e-60 for v in a[0]["(a)"].values())


def test_merge(setup, tmp_path):
    """Panel files merge into the one-file record; merge refuses a panel in two files and a header that differs."""
    bases, ch, ph, at = setup
    whole = W.build("t", 2, "r4", 0, 2, (2,), out_dir=str(tmp_path / "w"), bases=bases, phis={2: ph})[2]
    d = tmp_path / "p"
    for pan in (("P0",), ("P1", "P2")):
        W.build("t", 2, "r4", 0, 2, (2,), pan, out_dir=str(d), bases=bases, phis={2: ph})
    m = W.merge("t", 2, out_dir=str(d))
    assert R._timeless(m["rows"]) == R._timeless(whole["rows"]) and m["panels"] == ["P0", "P1", "P2"]
    assert all(m[f] == whole[f] for f in W.HEADER)
    rec = json.load(open(d / "t_phi2_P0.json"))
    json.dump(rec, open(d / "t_phi2_P0again.json", "w"))
    with pytest.raises(SystemExit):
        W.merge("t", 2, out_dir=str(d))
    os.remove(d / "t_phi2_P0again.json")
    rec["k0"] = "1"
    json.dump(rec, open(d / "t_phi2_P0.json", "w"))
    with pytest.raises(SystemExit):
        W.merge("t", 2, out_dir=str(d))


def test_lin_is_linear(setup):
    """The separation test's estimator is linear in the rows: lin of a record with every row (full and smooth) and
    the residue doubled is twice lin of the record."""
    bases, ch, ph, at = setup
    rec = W.run_rows(ch, ph, R.DEFAULT_PANELS, workers=2, at=at)
    two = json.loads(json.dumps(rec))
    with mp.workdps(40):
        for r in two["rows"]:
            for u in W.PARTS:
                for key in (u, f"{u} smooth"):
                    r[key] = mp.nstr(2 * mp.mpf(r[key]), 30)
        two["residue"] = {u: mp.nstr(2 * mp.mpf(v), 30) for u, v in rec["residue"].items()}
        for u in W.PARTS:
            i1, qp = W.lin(rec, u)
            j1, jp = W.lin(two, u)
            assert abs(j1 - 2 * i1) <= mp.mpf("1e-12") * (1 + abs(i1)) and abs(jp - 2 * qp) <= mp.mpf("1e-12") * (1 + abs(qp))


def test_extra_read(setup, tmp_path):
    """extra_read's step between a record and the same record with every row and residue doubled is lin of the record
    (lin is linear), at each Phi, and its cross term between two Phi is lin's change."""
    bases, ch, ph, at = setup
    rec = W.run_rows(ch, ph, R.DEFAULT_PANELS, workers=2, at=at)
    a_dir, b_dir = tmp_path / "a", tmp_path / "b"
    os.makedirs(a_dir)
    os.makedirs(b_dir)
    with mp.workdps(40):
        two = json.loads(json.dumps(rec))
        for r in two["rows"]:
            for u in W.PARTS:
                for key in (u, f"{u} smooth"):
                    r[key] = mp.nstr(2 * mp.mpf(r[key]), 30)
        two["residue"] = {u: mp.nstr(2 * mp.mpf(v), 30) for u, v in rec["residue"].items()}
        for om in (2, 3):       # the same rows filed as two Phi: the cross term is 0
            for d, r in ((a_dir, rec), (b_dir, two)):
                x = dict(r, omega=om)
                json.dump(x, open(d / f"sep_ch2_t_phi{om}.json", "w"))
        lines = W.extra_read(str(a_dir), str(b_dir), omega_ch=2)
        want = mp.nstr(W.lin(rec, "Q")[0], 8)
    q = [ln for ln in lines if ln.startswith("part Q:")][0]
    assert f"Phi(2) {want}" in q and f"Phi(3) {want}" in q
    assert any(ln.startswith("  cross term Phi 2 -> 3: 0.0") for ln in lines)
