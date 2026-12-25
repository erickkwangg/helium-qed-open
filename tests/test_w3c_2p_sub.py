"""W3c run 54: the subtracted form's T+ sources sigma = E b - <H F|X> of P_L3 for 2³P in ³Fᵒ, ³Dᵒ and ³Pᵒ
(helium/checks/w3c/he_2p_sub.py, NOTES.md section 67), on model bases and the non-interacting 1s2p state only.

(S1) the identity in place of H gives he_2p_odd.source_matrix exactly; (S2) a basis function in place of X gives the
exact H of fast_matrices (H on the bra against H on the ket); (S3) on 1s2p, c^T sigma = 2 <X|X>; planted errors in a
coupling and in a T+ coefficient are caught; the singular integrals as dispatched agree with he_pl2's quadrature, and
an index pattern without a closed form raises; and (run 56) main passes each read command's channels, rungs and options
to readings(). About 30 s in all; the 1s2p tests and the quadrature comparisons (8 tests, about 27 s) are marked slow,
and the other 15 take about 3 s."""
import os
import sys
from fractions import Fraction

import mpmath as mp
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "wavefunctions"))

import derive_odd_channels as dc  # noqa: E402
import he_2p_odd as odd  # noqa: E402
import he_2p_sub as sub  # noqa: E402


@pytest.mark.parametrize("channel", ["Fo", "Do"])
def test_s1_identity_in_place_of_h_gives_source_matrix(channel):
    r = sub.check_s1(channel, odd.model_basis(channel, omega=1), sub.model_p_basis())
    assert r == {"vel": True, "len": True}


@pytest.mark.parametrize("channel", ["Fo", "Do"])
@pytest.mark.parametrize("lam", [1, 0])
def test_s2_h_on_the_bra_equals_the_exact_h(channel, lam):
    ok, H = sub.check_s2(channel, odd.model_basis(channel, omega=1), lam=lam)
    assert ok and H.nrows() > 5


@pytest.mark.slow
@pytest.mark.parametrize("channel", ["Fo", "Do"])
def test_s3_on_1s2p(channel):
    r = sub.check_s3(channel)
    assert r["sing_sigma"] > 0                     # sigma does carry singular integrals here
    assert abs(r["diff"]) < mp.mpf(10) ** -100
    assert abs(r["lhs"]) > 1


def test_s2_catches_a_changed_coupling():
    saved = dict(dc.LAP["Fo"])
    try:
        dc.LAP["Fo"][(3, 4)] = -3                    # -4 in the table (he_2p_odd's own sabotage case)
        basis = odd.model_basis("Fo", omega=1)
        H = odd.build_matrices("Fo", basis, 2)[0]
        ok, _ = sub.check_s2("Fo", basis, H=H)
        assert not ok
    finally:
        dc.LAP["Fo"].clear()
        dc.LAP["Fo"].update(saved)


@pytest.mark.slow
def test_s3_catches_a_changed_tplus_coefficient():
    saved = dc.TPLUS["Do"]["vel"][2]
    try:
        dc.TPLUS["Do"]["vel"][2] = [("W", Fraction(-11, 20))]          # -1/2 in the table
        r = sub.check_s3("Do")
        assert abs(r["diff"]) > mp.mpf(10) ** -3
    finally:
        dc.TPLUS["Do"]["vel"][2] = saved


def _po_model():
    import po
    return po.po_set(2, "1", "2") + po.po_set(2, "3/5", "2")


def test_po_s1_identity_in_place_of_h_gives_po_source_vector():
    assert sub.po_check_s1(_po_model(), sub.model_p_basis()) == {"vel": True, "len": True}


@pytest.mark.parametrize("lam", [1, 0])
def test_po_s2_h_on_the_bra_equals_the_exact_h(lam):
    ok, H = sub.po_check_s2(_po_model(), lam=lam)
    assert ok and H.nrows() == 20


@pytest.mark.slow
def test_po_s3_on_1s2p():
    r = sub.po_check_s3()
    assert r["sing_sigma"] > 0
    assert abs(r["diff"]) < mp.mpf(10) ** -100
    assert abs(r["lhs"]) > 1


def test_unknown_index_pattern_raises():
    integ = sub.Integrator()
    with pytest.raises(ValueError):
        integ.singular((-2, -2, 0), sub.Q(3), sub.Q(2))
    with pytest.raises(ValueError):
        integ.singular((0, -1, -3), sub.Q(3), sub.Q(2))


@pytest.mark.slow
@pytest.mark.parametrize("idx", [(0, -2, 6), (-2, 3, 1), (2, 1, -2), (-1, 8, -2)])
def test_singular_integrals_against_quadrature(idx):
    import he_pl2
    integ = sub.Integrator()
    for A, B in ((sub.Q(11), sub.Q(13, 5)), (sub.Q(13, 5), sub.Q(3))):
        v = integ.singular(idx, A, B)
        q = he_pl2.quad_I(idx[0], idx[1], idx[2], 0, str(A), str(B))
        with mp.workdps(60):
            assert abs(mp.mpf(v) / q - 1) < mp.mpf(10) ** -55


@pytest.mark.parametrize("argv, chans, steep, mc, both", [
    (["read", "3", "5", "10"], ("Fo", "Do", "Po"), ("5", "10"), 1, False),
    (["readc2", "3", "Fo,Do", "5"], ("Fo", "Do"), ("5",), 2, False),
    (["readboth", "3", "Fo", "5", "10"], ("Fo",), ("5", "10"), 1, True),
    (["readch", "4", "Fo,Do", "5", "2560"], ("Fo", "Do"), ("5", "2560"), 1, False),
])
def test_main_passes_the_reading_options(monkeypatch, capsys, argv, chans, steep, mc, both):
    """Run 56: main's read commands reach readings() with these channels, rungs and options (readings not run)."""
    seen = {}

    class _E:
        def str(self, *a, **k):
            return "E"

    def fake(omega, steep_, channels, show, steep_max_c, steep_both):
        seen.update(omega=omega, steep=steep_, channels=channels, mc=steep_max_c, both=steep_both)
        return dict(n_p=0, E=_E())

    monkeypatch.setattr(sub, "readings", fake)
    sub.main(argv)
    assert seen == dict(omega=int(argv[1]), steep=steep, channels=chans, mc=mc, both=both)
