"""W3c run 60: he_2p_sub_rows.py, the subtracted form's rows -R_N(k)/10 of P_L3 for 2³P at k >= 0 in all six channels,
with the ³Pᵒ own level and the ³S channel's 2³S pole deflated (NOTES.md section 73).

On the shared 2³P state at omega 2 without steep functions (fast) and with std5 (slow): (R1) the k = 0 values and the
A3_N parts equal the stored readings of the same bases; (R2) deflated = plain solve at each k; (R3) the residues equal
those read off plain solves on both sides of each pole; (R4) k (k R_N/10 - A3_N) tends to C_N like 1/k; (R5) in ³S the
subtracted residue's factors are k_s times the plain sources' to 1 %. And the pseudostate trial (eig_trial) at omega 2
in ³S: the sum over approximate eigenvectors equals the plain solves to 1e-90 relative (fast). And (run 61, NOTES.md
section 74) the fast route SubRows.fast at omega 2 (fast_check): FLINT's approximate solve with the dual correction, at
384 and 256 bits, equals the ball solves to 1e-90 relative in every channel, deflated and plain, at every k of the grid;
the fast build's parts (build_check) equal the ball build's; and the rows by the fast route alone (fast_rows) give the
stored k = 0 readings and A3_N parts (R1').
"""
import os
import sys

import flint
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

import he_2p_sub_rows as R  # noqa: E402

STD5 = ("5", "10", "40", "160", "640", "2560")


def _check(out):
    assert set(out["r1"]) == {"Fo", "Do", "Po", "S", "Pe", "De"}
    for L, (n_ok, _, ok0, _, oka) in out["r1"].items():
        assert n_ok and ok0 and oka, L
    for row in out["rows"]:
        assert row["dmax"] < flint.arb("1e-60"), row["k"]
    for L, (a, a_plain) in out["r3"].items():
        assert abs(a - a_plain) < abs(a) * flint.arb("1e-10"), L
    d = out["data"]
    assert flint.arb("0.040") < d["S"]["kpole"] < flint.arb("0.045")
    assert flint.arb(0) < d["Po"]["kpole"] < flint.arb("1e-3")
    for r in d["S"]["ratio"]:
        assert abs(r - 1) < flint.arb("0.01")
    gaps = [abs(b["g"] - out["C"]) for b in out["big"]]
    assert gaps[-1] < abs(out["C"]) * flint.arb("1e-8")
    for g1, g2 in zip(gaps[:-1], gaps[1:]):
        assert g2 < g1 / 50
    assert out["rows"][0]["k"] == "0"


def test_rows_omega2():
    out = R.case(2, (), ks=("0", "1/10", "1000"), big=("1000000000000", "100000000000000"))
    _check(out)
    # without steep functions the basis's spectrum ends low enough that at k = 1000 k R_N/10 - A3_N is near C_N/k
    last = out["rows"][-1]
    k = R.kval(last["k"])
    assert abs(-k * last["q"] - out["A3"]) < 2 * abs(out["C"]) / k


@pytest.mark.slow
def test_rows_omega2_std5():
    out = R.case(2, STD5, ks=("0", "1/100", "1", "100000"),
                 big=("1000000000000", "100000000000000", "10000000000000000"))
    _check(out)


def test_eig_trial_omega2():
    out = R.eig_trial(2, (), ("S",))
    rows = out["S"]["rows"]
    assert len(rows) == 6
    for name, q, p in rows:
        assert abs((q - p).mid()) < abs(p.mid()) * flint.arb("1e-90"), name


def test_fast_route_omega2():
    out = R.fast_check(2, (), fprecs=(384, 256))
    assert len(out["rows"]) == len(R.KS)
    assert out["worst"]["ball"] < 1e-80
    for fp in (384, 256):
        rel_defl, rel_plain, rel_est = out["worst"][fp]
        assert rel_defl < 1e-90 and rel_plain < 1e-90, fp
    # the correction removes a first-order term of about 1e-110 at 384 bits and 1e-72 at 256 bits
    assert out["worst"][384][2] < 1e-100
    assert out["worst"][256][2] < 1e-60
    # the totals: deflated fast values in ³Pᵒ and ³S against the plain ball sum, so the deflation's own gap (R2, about
    # 1e-89 here) enters
    old = flint.ctx.prec
    flint.ctx.prec = 384   # fast_check returns with FLINT's default 53 bits restored
    try:
        for row in out["rows"]:
            for fp in (384, 256):
                assert abs(row["fast"][fp] - row["q"].mid()) < abs(row["q"].mid()) * flint.arb("1e-80"), (row["k"], fp)
    finally:
        flint.ctx.prec = old


def test_fast_build_omega2():
    out = R.build_check(2, (), fprecs=(384, 256))
    assert set(out) == {"Fo", "Do", "Po", "S", "Pe", "De"}
    for L, res in out.items():
        assert res[384]["a3"] < 1e-90 and res[256]["a3"] < 1e-90, L
        assert res[384]["c"] < 1e-90 and res[256]["c"] < 1e-60, L
        if L in R.POLE_SHIFT:
            for fp in (384, 256):
                assert res[fp]["ez"] < 1e-100 and res[fp]["kpole"] < 1e-100, (L, fp)
                assert res[fp]["dz"] < 1e-70 and res[fp]["A"] < 1e-60, (L, fp)


def test_fast_rows_omega2():
    out = R.fast_rows(2, (), ks=("0", "1", "1000000"))
    assert set(out["r1"]) == {"Fo", "Do", "Po", "S", "Pe", "De"}
    for L, (n_ok, _, ok0, _, oka) in out["r1"].items():
        assert n_ok and ok0 and oka, L
    for row in out["rows"]:
        assert row["est"] < abs(row["q"]) * flint.arb("1e-100"), row["k"]
