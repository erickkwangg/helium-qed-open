"""W3c run 36: the ³S, ³Pᵉ and ³Dᵉ channels of 2³P and their sources (helium/checks/w3c/he_2p_channels.py,
NOTES.md section 49). Exact rational identities only; no QED number."""
import os
import sys
from fractions import Fraction

import flint

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

import he_2p_channels as hc  # noqa: E402

Q = flint.fmpq
SETS = [(Fraction(3, 5), Fraction(2)), (Fraction(5, 2), Fraction(5, 2))]


def test_s_source_equals_minus_po_b_vector_by_parts():
    """(I1): <chi|grad . Phi_f> = -<grad chi|Phi_f>, the right side from R3c's po.b_vector."""
    n, m, worst = hc.identity_i1(chan_omega=2, p_omega=1, sets=((Fraction(3, 5), Fraction(2)),))
    assert (n, m) == (10, 4)
    assert worst == 0


def _i3_channels():
    return {"S": hc.channel_basis("S", 2, [(1, 2)]), "Pe": hc.channel_basis("Pe", 1, [(1, 2)]),
            "De": hc.channel_basis("De", 1, [(1, 2)])}


def test_exact_eigenstate_identity_each_channel():
    """(I3): for the non-interacting 1s2p state, b = -(H0 - E0 S) S^-1 l exactly in every channel."""
    res = hc.identity_i3(_i3_channels())
    assert res == {"S": 0, "Pe": 0, "De": 0}


def test_exact_eigenstate_identity_catches_a_wrong_source(monkeypatch):
    """A wrong factor in the ³Dᵉ velocity source (s_3 doubled) breaks (I3)."""
    orig = hc.de_source

    def bad(f, form):
        d = orig(f, form)
        if form == "vel":
            d[3] = [(hc.lin((2, m)), k) for m, k in d[3]]
        return d

    monkeypatch.setattr(hc, "de_source", bad)
    res = hc.identity_i3({"De": _i3_channels()["De"]})
    assert res["De"] != 0


def test_weights_identity_exact():
    """(I2): sum_L W_L b_L^T S_L^-1 l_L = -3 N with YPP18's weights 1/3, 1/2, 1/4, for a fixed rational P state."""
    pb = hc.p_basis_of(1, SETS)
    x = [Q(k % 5 - 2, k % 3 + 1) for k in range(len(pb))]
    total, target, parts = hc.identity_i2(x, pb, hc.chan_for(1, SETS))
    assert total == target
    assert all(v != 0 for v in parts.values())


def test_weights_identity_catches_a_wrong_weight(monkeypatch):
    pb = hc.p_basis_of(1, SETS)
    x = [Q(k % 5 - 2, k % 3 + 1) for k in range(len(pb))]
    monkeypatch.setitem(hc.WEIGHTS, "Pe", Q(1, 3))
    total, target, _ = hc.identity_i2(x, pb, hc.chan_for(1, SETS))
    assert total != target


def test_repulsion_matrix_matches_solver_s_channel():
    """The ³S repulsion matrix used for H0 equals twice solver.py's repulsion part (solver.py drops 2 pi^2)."""
    import solver
    basis = hc.channel_basis("S", 2, SETS)
    W = hc.repulsion_matrix("S", basis)
    el = solver._Elements(max(f.a + f.b + f.c for f in basis))
    for i, f in enumerate(basis):
        for j, g in enumerate(basis):
            w1 = el.pair(f, g)[3]
            w2 = el.pair(f, g.swapped())[3]
            assert W[i, j] == 2 * (w1 - w2)


def test_pk_deflation_on_helium_s_channel():
    """he_2p_pk.py on the shared 2³P state at omega 3: the deflated ³S channel plus its pole equals the plain solves away
    from k0, the residue read off plain solves at k0 -+ 1e-30 equals W_S c^2/N, P(0) is the k = 0 guard (near -3), and the
    basis's large-k limit lies below <P^2>."""
    import he_2p_pk as pk
    ch = pk.Channels(3)
    with ch._ctx():
        assert abs(float((ch.k0 - flint.arb("0.0420711")).mid())) < 1e-6   # omega 3 (0.042 065 19 at omega 9, run 35)
        for k in (flint.arb(0), flint.arb("0.01"), flint.arb(1), flint.arb(100)):
            pole, smooth = ch.total(k)
            plain = ch.plain("S", k) + ch.plain("Pe", k) + ch.plain("De", k)
            assert abs(float((pole + smooth - plain).mid())) < 1e-50
        delta = flint.arb("1e-30")
        side = [(ch.k0 - k) * ch.plain("S", k) for k in (ch.k0 - delta, ch.k0 + delta)]
        assert abs(float(((side[0] + side[1]) / 2 - ch.A).mid())) < 1e-50
        pole, smooth = ch.total(flint.arb(0))
        assert abs(float((pole + smooth + 3).mid())) < 3e-4
        p2, _ = ch.p2_expect()
        assert 0 < float((p2 - ch.large_k_limit()).mid()) < 0.2
