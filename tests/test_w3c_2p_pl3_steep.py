"""W3c run 52: steep functions in the odd (T) and even (W) channels of P_L3 for the shared 2³P state
(helium/checks/w3c/he_2p_pl3_steep.py, he_2p_t0.t_chan and he_2p_channels.chan_for with steep = a ladder). The new bases
are supersets that still hold the length functions, so the exact k = 0 identities (T0), (IW) and (I2) must hold on them
for any state; the ³Pᵒ deflation must still equal the plain solves; the T part's projection norm can only grow. On the
shared state at omega 2 with the two-step ladder (10, 160): one build of about 17 s, so the four tests that use it are
marked slow; the exact model-basis checks of the steep rows ((O4) in the odd channels, (IW) in the even ones) take about
3 s."""
import os
import sys

import flint
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "wavefunctions"))

import he_2p_odd as odd  # noqa: E402
import he_2p_pl3 as pl3  # noqa: E402
import he_2p_pl3_steep as ps  # noqa: E402
import he_2p_t0 as t0  # noqa: E402
from states import STATE_SETUPS  # noqa: E402

LADDER = ("10", "160")


@pytest.fixture(scope="module")
def trial():
    ps.LADDERS["test"] = LADDER
    p, o = ps.trial(2, "test", g3=flint.arb(0))
    return p, o


def _f(x):
    return float(x.mid())


def test_t_chan_default_unchanged_and_steep_superset():
    sets = STATE_SETUPS["2^3P"]["sets"]
    plain = t0.t_chan(2, sets)
    assert {L: len(b) for L, b in plain.items()} == {"Po": 105, "Do": 30, "Fo": 60}     # run 51's sizes at omega 2
    steep = t0.t_chan(2, sets, steep=LADDER)
    for L in plain:
        assert steep[L][:len(plain[L])] == plain[L]
    # 4 pairs (kappa, o); degree <= 1 gives 4 primitives (a, b, c), all with a, c <= 1: per pair 2 kinds of Fo, 1 of Do,
    # and Po in both orders
    assert {L: len(steep[L]) - len(plain[L]) for L in plain} == {"Po": 4 * 2 * 4, "Do": 4 * 4, "Fo": 4 * 2 * 4}
    extra = steep["Fo"][len(plain["Fo"]):]
    assert all(f.a <= 1 and f.c <= 1 and str(f.alpha) in LADDER for _, f in extra)


@pytest.mark.slow
def test_exact_identities_hold_on_the_steep_bases(trial):
    _, o = trial
    for name in ("T0", "IW", "I2"):
        v, tg = o["guards"][name]
        assert abs(_f(v - tg)) < 1e-80 * max(1.0, abs(_f(tg))), name


@pytest.mark.slow
def test_t0_sees_the_steep_length_sources_only(trial):
    # S^-1 l is the length function's own coefficient vector, which lives on the old functions, so (T0) tests the steep
    # functions' length sources (against S) but not their velocity sources: a changed steep l entry is caught, a changed
    # steep b entry is not (the velocity sources are tested by (O4) below)
    p, _ = trial
    d = p.tc.data["Fo"]
    n_plain = 60
    for key, seen in (("l", True), ("b", False)):
        orig = d[key]
        v = flint.arb_mat(orig)
        v[n_plain, 0] = v[n_plain, 0] * flint.arb(flint.fmpq(11, 10)) + flint.arb("1e-3")
        d[key] = v
        try:
            m, r = p.tc.r2_identity()
        finally:
            d[key] = orig
        assert (abs(_f(m - r)) > 1e-12) == seen, key
    m, r = p.tc.r2_identity()
    assert abs(_f(m - r)) < 1e-80


def _o4_vector(channel, others, plant=None):
    """(O4) of he_2p_odd.tplus_identity on the 1s2p state (lam = 0), returning the residual vector and the basis; with
    plant = i, the velocity source's row i is changed by 1/1000 first."""
    Z = flint.fmpq(2)
    if channel == "Po":
        import po
        basis = po.po_set(2, Z / 2, Z) + po.po_set(2, Z, Z / 2)
        for al, be in others:
            basis += po.po_set(2, al, be)
        H0, S = po.build_matrices(basis, Z, sign=-1, lam=0)
        f0 = odd.Primitive(0, 0, 0, Z / 2, Z)
        b, l = odd.po_source_vector(basis, f0, "vel"), odd.po_source_vector(basis, f0, "len")
    else:
        basis = odd.odd_set(channel, 1, Z / 2, Z) + odd.odd_set(channel, 1, Z, Z / 2)
        for al, be in others:
            basis += odd.odd_set(channel, 1, al, be)
        H0, S = odd.fast_matrices(channel, basis, Z, lam=0)
        f0 = odd.Primitive(0, 0, 0, Z / 2, Z)
        b = odd.source_matrix(channel, basis, [f0], "vel")
        l = odd.source_matrix(channel, basis, [f0], "len")
    if plant is not None:
        b[plant, 0] = b[plant, 0] + flint.fmpq(1, 1000)
    E0 = -Z * Z / 2 - Z * Z / 8
    r = 2 * b + (H0 - E0 * S) * S.solve(l)
    return r, b, basis


@pytest.mark.parametrize("channel,others", [("Fo", (("10", "3/5"), ("160", "2"))), ("Do", (("10", "3/5"), ("160", "2"))),
                                            ("Po", (("10", "3/5"), ("3/5", "10")))])
def test_o4_holds_on_steep_rows_and_catches_a_changed_steep_source(channel, others):
    r, b, basis = _o4_vector(channel, others)
    n = len(basis)
    steep = [i for i, f in enumerate(basis) if max((f[1] if isinstance(f, tuple) else f).alpha,
                                                  (f[1] if isinstance(f, tuple) else f).beta) >= 10]
    assert steep and all(r[i, 0] == 0 for i in range(n))
    assert max(abs(b[i, 0]) for i in steep) > 0
    r2, _, _ = _o4_vector(channel, others, plant=steep[-1])
    assert r2[steep[-1], 0] != 0


def test_iw_exact_with_a_steep_pair():
    import he_2p_channels as hc
    import he_2p_w as hw
    from fractions import Fraction
    for sets in ([(Fraction(3, 5), Fraction(2)), (Fraction(10), Fraction(3, 5))],
                 [(Fraction(3, 5), Fraction(2)), (Fraction(3, 5), Fraction(160))]):
        worst, scale, _ = hw.identity_iw(hc.p_basis_of(1, sets), hc.chan_for(1, sets))
        assert worst == 0 and scale > 0


@pytest.mark.slow
def test_po_deflation_on_the_steep_basis(trial):
    _, o = trial
    assert abs(_f(o["defl_a"])) < 1e-60
    assert 0 < _f(o["kp"]) < 1e-3 and 0 < _f(o["Ap"]) < 1e-5


@pytest.mark.slow
def test_t_projection_norm_grows_with_the_steep_functions(trial):
    _, o = trial
    p0 = pl3.PL3(2)
    t2_0, _ = p0.tc.constants_N()
    t2_s = o["const"]["T2"]
    assert _f(t2_s) > _f(t2_0)
    for L in ("Po", "Do", "Fo"):
        with p0.tc._ctx():
            d = p0.tc.data[L]
            plain = t0.TWEIGHTS[L] * (d["b"].transpose() * d["S"].solve(d["b"]))[0, 0] / p0.N
        assert _f(o["parts"][L][0]) >= _f(plain) - 1e-30


def test_steep_odd_matrices_exactly_symmetric():
    basis = [(k, f) for k, f in t0.t_chan(1, STATE_SETUPS["2^3P"]["sets"], steep=LADDER)["Fo"]]
    H, S = odd.fast_matrices("Fo", basis, 2)
    assert odd.is_symmetric(H) and odd.is_symmetric(S)
    assert odd.positive_definite(S)


@pytest.mark.slow
def test_rows_printed_one_at_a_time_are_read_by_summary(trial, capsys, tmp_path):
    # run 53: main prints the constants first and then each row when it is done (row_values, print_row); summary must
    # still read those rows into the trial's block, and each must equal k P_L3 and its rest against G3_N, F3_N
    p, o = trial
    rows = list(ps.row_values(p, o, ("1000",)))
    k = pl3.kval("1000")
    with p.tc._ctx():
        v = k * p.value(k)
    c = o["const"]
    assert rows[0][0] == "1000"
    # two separate evaluations: their midpoints agree within arb's radii (about 5e-16 relative here, run 53)
    assert abs(_f(rows[0][1][0] - v)) <= 1e-12 * abs(_f(v))
    assert abs(_f(rows[0][1][1] - (v - c["G3"] * k * k - c["F3"] * k))) <= 1e-12 * abs(_f(v))
    capsys.readouterr()
    ps.print_trial(o)
    ps.print_row(*rows[0])
    out = tmp_path / "out.txt"
    out.write_text(capsys.readouterr().out, encoding="utf-8")
    parsed = ps.summary(str(out))
    assert len(parsed) == 1 and set(parsed[0]["rows"]) == {1000}
    assert abs(parsed[0]["rows"][1000][0] - _f(v)) <= 1e-9 * abs(_f(v))
