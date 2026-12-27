"""W3c run 98: the one-electron model of section 114 (helium/checks/w3c/hyd_ver_gap.py): the regularized P_ver of
He+(1s) on helium-shaped channel bases, its checks, and the stored records behind section 114's tables. One electron
only; no helium number."""
import ast
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import hyd_ver_gap as g  # noqa: E402


@pytest.fixture(scope="module")
def store():
    import json
    return json.load(open(g.ROWS))


def test_checks():
    """n = 0 against hyd_pl1_ver.Ver (mpmath, 60 digits), the n >= 1 matrices exact on 3p's span, and the large-k
    limit P_ver -> -g."""
    out = g.check()
    assert out["vs Ver (n = 0)"] < mp.mpf("1e-45")
    for key in ("3p eigenvalue", "3p residual", "3p <1/r>", "3p <p (1/r) p>"):
        assert out[key] < mp.mpf("1e-45"), key
    assert out["large k: g"] > mp.mpf("1e-4")
    assert out["large k: |P_ver + g| at 1e13"] < mp.mpf("1e-14")


def test_helium_nodes_copy():
    """HE_KS is he_2p_ver_lnk.KS (read from its source; nothing imported)."""
    src = open(os.path.join(HERE, "he_2p_ver_lnk.py"), encoding="utf-8").read()
    tree = ast.parse(src)
    ks = [ast.literal_eval(n.value) for n in tree.body
          if isinstance(n, ast.Assign) and any(getattr(t, "id", None) == "KS" for t in n.targets)]
    assert ks == [g.HE_KS]


def test_bases():
    """The model's bases: the core, the ladder's steep pairs, sets and dropped exponents."""
    b = g.basis("r2xa")
    assert len(b) == 6 + 2 * 16
    assert b[:6] == [(n, "2") for n in range(6)]
    assert len(g.basis("r2xa", 6, (("5", 5),))) == 43
    assert len(g.basis("r2xa", 6, drop=("15",))) == 36
    assert len(g.basis("L240")) == 240 and all(n == 0 for n, _ in g.basis("L240"))


def test_stored_record_rebuilt(store):
    """One stored record (r2x, core n < 6) rebuilt: its gap and three rows."""
    rec = store[g.key_of("r2x")]
    R = g.VRows(g.basis("r2x"))
    assert R.n == rec["functions"] == 32
    with mp.workdps(50):
        assert abs(mp.mpf(R.gap.mid().str(50, radius=False)) - mp.mpf(rec["gap"])) < mp.mpf("1e-45")
        for k in ("10", "1000", "100000"):
            assert abs(mp.mpf(R.y(k).mid().str(50, radius=False)) - mp.mpf(rec["rows"][k][0])) < mp.mpf("1e-40"), k


def test_gaps_and_reference(store):
    """Gaps are positive and fall as the bases grow; the reference agrees with its check ladder."""
    with mp.workdps(40):
        gap = {lad: mp.mpf(store[g.key_of(lad)]["gap"]) for lad in ("r2x", "r2xa", "r2xq", "r2xql")}
        assert gap["r2x"] > gap["r2xa"] > gap["r2xq"] > gap["r2xql"] > 0
        ref, chk = store[g.key_of(g.REF)], store[g.key_of(g.REF_CHECK)]
        assert abs(g.i1(ref) - g.i1(chk)) < mp.mpf("1e-15")
    assert mp.mpf(ref["gap"]) < mp.mpf("1e-20")
    for rec in (ref, chk):
        assert max(v[1] for v in rec["rows"].values()) < 1e-30


def test_section_114_numbers(store):
    """Section 114's key results from the stored records: K of the bottom steps 1.36 to 1.54e6 below 1e4 (and about
    1.4e6 for one pair anywhere in 0.7 to 25), the set at 5 removes r2xa's whole miss, the residual after it has a
    negative ratio of order -5e7, and helium's trapezoid gives the same K to 1.5 %."""
    with mp.workdps(40):
        _section_114(store)


def _section_114(store):
    ref = store[g.key_of(g.REF)]
    I_ref = g.i1(ref)

    def miss(rec):
        return I_ref - g.i1(rec), mp.mpf(rec["gap"])

    def K(a, b):
        (ma, ga), (mb, gb) = miss(a), miss(b)
        return (ma - mb) / (ga - gb)

    r2x, r2xa = store[g.key_of("r2x")], store[g.key_of("r2xa")]
    c7 = store[g.key_of("r2xa", 7)]
    s5 = store[g.key_of("r2xa", 6, (("5", 5),))]
    for a, b in ((r2x, r2xa), (r2xa, c7), (r2xa, s5)):
        assert mp.mpf("1.3e6") < K(a, b) < mp.mpf("1.45e6")
    for kap in ("0.7", "2.5", "12", "25"):
        p = store[g.key_of("r2xa", 6, ((kap, 2),))]
        assert mp.mpf("1.35e6") < K(r2xa, p) < mp.mpf("1.41e6"), kap
    m5, g5 = miss(s5)
    ma, _ = miss(r2xa)
    assert abs(m5) < mp.mpf("1e-5") * ma
    assert mp.mpf("-6e7") < m5 / g5 < mp.mpf("-3e7")
    ta, t5 = g.i1_trap(r2xa), g.i1_trap(s5)
    kt = (t5 - ta) / (mp.mpf(r2xa["gap"]) - g5)
    assert abs(kt / K(r2xa, s5) - 1) < mp.mpf("0.015")


def test_tail_estimator_step():
    """The bottom step r2x -> r2xa through W3c's tail estimator (hep_el1_tail.fit and t_beyond on the 8 P2 nodes
    with k >= 300): the fitted tail moves by about 27 (EFGHI) and 7 (EGHI) times the step's change below 1e4."""
    import hep_el1_tail as ht
    with mp.workdps(40):
        ks = g.p2_nodes()
        assert len(ks) == 8 and min(mp.mpf(k) for k in ks) > 300
        A, B = g.VRows(g.basis("r2x")), g.VRows(g.basis("r2xa"))
        dg = mp.mpf((A.gap - B.gap).mid().str(40, radius=False))
        pts = [(mp.mpf(k), mp.mpf(k) ** mp.mpf("1.5") * mp.mpf((B.y(k) - A.y(k)).mid().str(40, radius=False)))
               for k in ks]
        kt = {}
        for form in ("EFGHI", "EGHI"):
            sol, _ = ht.fit(pts, form)
            kt[form] = ht.t_beyond(form, sol, ht.K) / dg
        assert mp.mpf("3.5e7") < kt["EFGHI"] < mp.mpf("3.9e7")
        assert mp.mpf("9e6") < kt["EGHI"] < mp.mpf("1.05e7")
