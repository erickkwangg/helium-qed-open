"""W3c run 72: P_ver of helium 2³P in the ³Dᵉ channel by one generic form for tensor functions, with its polynomial
weights from SymPy (helium/checks/w3c/he_2p_verd.py; helium/checks/w3c/NOTES.md section 86); and P_ver(0) in closed form
in the three even channels, and by the channel solves. Blind checker code; the checks compare two routes to the same
exact quantity."""
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
W3C = os.path.join(HERE, "..", "helium", "checks", "w3c")
sys.path.insert(0, W3C)


@pytest.fixture(scope="module")
def G():
    import mpmath as mp
    import he_2p_verd as mod
    mp.mp.dps = mod.ea.DPS
    mod.dp.hb.install()
    return mod


def test_contractions_equal_r3c(G):
    """(g2): SymPy's C_ab = P[t_a] : P[t_c] equals R3c's de.CONTRACTIONS exactly for all nine pairs."""
    assert all(G.contraction_check().values())


def test_invariant_fit_rejects_a_non_invariant(G):
    """to_invariant must refuse a polynomial that is not rotation invariant (here x1's first component squared)."""
    sp, x1, x2 = G._sym()
    with pytest.raises(ValueError):
        G.to_invariant(x1[0] ** 2, sp, x1, x2)
    assert G.to_invariant(x1.dot(x1) * x2.dot(x2) - x1.dot(x2) ** 2, sp, x1, x2) == {
        (1, 1, 0): G.Fraction(1), (0, 0, 2): G.Fraction(-1)}


def test_dl2_split_exact_and_rejects(G):
    """The r^0 part of a Breit weight must be Dl^2 q: rho_1 rho_2 gives q = 1/4 and rest -r^4/4; a weight without the
    Dl^2 factor raises."""
    q, rest = G.dl2_split(G.mm(G.RHO1, G.RHO2))
    assert q == {(0, 0, 0): G.Q(1, 4)}
    assert rest == {(0, 0, 4): G.Q(-1, 4)}
    with pytest.raises(ValueError):
        G.dl2_split({(2, 0, 0): G.Q(1)})


def test_generic_equals_run71_for_scalar_and_pe(G):
    """(g1): with T = 1 and T = c the generic form equals he_2p_ver.element and element_pe part by part (two codes)."""
    import mpmath as mp
    ver = G.ver
    chan = G.C.chan_for(1, ver.SETS, 0, steep=("10",))
    for L, kind, fh, full, elf in (("S", "1", ver.first_half, ver.full, ver.element),
                                   ("Pe", "c", ver.pe_first_half, ver.pe_full, ver.element_pe)):
        basis = chan[L]
        idx = (0, len(basis) // 2, len(basis) - 1)
        for i in idx:
            for j in idx:
                a = elf(fh(basis[i]), full(basis[j]))
                b = G.element_t(kind, fh(basis[i]), kind, full(basis[j]))
                for k in ver.NAMES:
                    assert abs(a[k] - b[k]) < mp.mpf(10) ** -40 * max(1, abs(a[k])), (L, k, i, j)


def _de_mats(G, omega, steep, workers=2):
    basis = G.C.chan_for(omega, G.ver.SETS, 0, steep=steep)["De"]
    G.all_terms((1, 2, 3))
    return basis, G.ver.build(basis, workers, sym=True, L="De")


def test_de_against_exact_and_symmetric(G):
    """(c1), (c2) on ³Dᵉ at omega 1 with a steep pair: T + V and S equal the exact channel matrices (he_2p_fastmat), and
    every part is symmetric although the lap and Breit forms are not symmetric term by term."""
    import mpmath as mp
    basis, mats = _de_mats(G, 1, ("10",))
    n = len(basis)
    H, S = G.C.channel_matrices("De", basis)
    Hm = [[mats["T"][i][j] + mats["V"][i][j] for j in range(n)] for i in range(n)]
    assert G.ver._rel(Hm, H) < mp.mpf(10) ** -45
    assert G.ver._rel(mats["S"], S) < mp.mpf(10) ** -45
    for part in ("mult0", "lap", "pfp", "breit", "Qm", "T"):
        assert G._asym(mats[part], n) < mp.mpf(10) ** -45, part


def test_de_sources_against_run36(G):
    """(c4): the ³Dᵉ velocity and length source functions give run 36's exact b and l (he_2p_channels.source_matrix)."""
    import flint
    import mpmath as mp
    basis = G.C.chan_for(1, G.ver.SETS, 0, steep=("10",))["De"]
    st = G.dp.State(1)
    for form in ("vel", "len"):
        b, _ = G.de_sources(basis, G.de_source_fns(st.vec, form))
        ex = G.C.source_matrix("De", basis, st.basis, form) * flint.fmpq_mat([[x] for x in st.xq])
        big = max(abs(G.ver._qmp(ex[i, 0])) for i in range(len(basis)))
        assert max(abs(b[i] - G.ver._qmp(ex[i, 0])) for i in range(len(basis))) < mp.mpf(10) ** -45 * big


def test_de_controls_break_symmetry(G):
    """Controls: one invariant scaled by 3/2 breaks the symmetry of exactly the parts it enters."""
    import mpmath as mp
    out = {}
    basis = G.C.chan_for(1, G.ver.SETS, 0, steep=("10",))["De"]
    n = len(basis)
    try:
        for name in ("M12", "P10"):
            G.BROKEN.clear()
            G.BROKEN["K"] = (name, G.Fraction(3, 2))
            G._TERMS.clear()
            G.all_terms((1, 2, 3))
            mats = G.ver.build(basis, 2, sym=True, L="De")
            out[name] = {k: G._asym(mats[k], n) for k in ("T", "lap", "breit")}
    finally:
        G.BROKEN.clear()
        G._TERMS.clear()
    assert out["M12"]["lap"] > 1e-3 and out["M12"]["breit"] < mp.mpf(10) ** -40 and out["M12"]["T"] < 1e-40
    assert out["P10"]["breit"] > 1e-2 and out["P10"]["lap"] < mp.mpf(10) ** -40 and out["P10"]["T"] < 1e-40


def test_pver0_closed_form_omega2(G):
    """P_ver(0) in closed form at omega 2: the by-parts check sum_L W_L <l_L|v_L>/N = -3 and the stored value."""
    import mpmath as mp
    out = G.pver0(2, hb_av=mp.mpf("-1.969856258337317"))
    assert abs(mp.mpf(out["sum_L W_L <l_L|v_L>/N (exactly -3 by parts)"]) + 3) < mp.mpf(10) ** -18
    assert abs(mp.mpf(out["P_ver(0)"]) - mp.mpf("-3.5671571405027")) < mp.mpf(10) ** -12


@pytest.mark.slow
def test_de_omega2_two_steep_pairs(G):
    """(c1), (c2) and (c5) on ³Dᵉ at omega 2 with steep pairs kappa 10 and 640 (81 functions)."""
    import mpmath as mp
    out = G.check_de(2, 3, steep=("10", "640"))
    assert mp.mpf(out["(c1) H"]) < mp.mpf(10) ** -45 and mp.mpf(out["(c1) S"]) < mp.mpf(10) ** -45
    assert max(mp.mpf(v) for v in out["(c2) asymmetry"].values()) < mp.mpf(10) ** -45
    assert max(mp.mpf(v) for v in out["(c5) element - matrix"].values()) < mp.mpf(10) ** -45
    assert mp.mpf(out["(c5) length function - sum rho chi, largest coefficient"]) < mp.mpf(10) ** -45


@pytest.mark.slow
def test_pver_n0_omega2(G):
    """P_ver,N(0) by the channel solves at omega 2: with x = -rho the three channels' matrices give the closed form
    (pver0's -3.567 157 140 5) at every printed digit, and the solve its stored value."""
    import mpmath as mp
    out = G.pver_n0(2, workers=2, hb_av=mp.mpf("-1.969856258337317"))
    assert abs(mp.mpf(out["P_ver(0), x = -rho (closed form by matrices)"]) - mp.mpf("-3.5671571405027")) < 1e-12
    assert abs(mp.mpf(out["P_ver,N(0), solve"]) - mp.mpf("-3.4187843567917")) < 1e-10


@pytest.mark.slow
def test_de_on_r4_ladder(G):
    """³Dᵉ on chan_for(1) with the r4 steep ladder (kappa 10 to 2560, 43 functions): (c1) on the whole basis and (c2) on
    random pairs from both bras, over each part's largest element."""
    import mpmath as mp
    out = G.timing_de(1, "r4", 2, npairs=8)
    assert mp.mpf(out["(c1) H"]) < mp.mpf(10) ** -45 and mp.mpf(out["(c1) S"]) < mp.mpf(10) ** -45
    key = [k for k in out if k.startswith("(c2) on")][0]
    assert max(mp.mpf(v) for v in out[key].values()) < mp.mpf(10) ** -45
