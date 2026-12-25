"""W3c run 51: P_L3(k) of the shared 2³P state assembled pointwise (helium/checks/w3c/he_2p_pl3.py): the ³Pᵒ channel's own
near-zero pole deflated, the exact (T0) tie of the T+ part's sources and weights, the assembly, and the large-k rows
against the basis's own G3_N and F3_N. On the shared state at omega 2 (one build, about 10 s; the file about 15 s)."""
import os
import sys

import flint
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "wavefunctions"))

import he_2p_pl3 as pl3  # noqa: E402
import he_2p_t0 as t0  # noqa: E402


@pytest.fixture(scope="module")
def p2():
    return pl3.PL3(2)


def _f(x):
    return float(x.mid())


def test_po_deflation_equals_plain_solve(p2):
    tc = p2.tc
    with tc._ctx():
        for name in ("0", "1/10", "10", "1000"):
            k = pl3.kval(name)
            pole, smooth = tc.total(k)
            plain = sum((tc.plain(L, k) for L in ("Po", "Do", "Fo")), flint.arb(0))
            assert abs(_f(pole + smooth - plain)) < 1e-60 * abs(_f(plain))


def test_po_residue_from_plain_solves(p2):
    tc = p2.tc
    with tc._ctx():
        assert 0 < _f(tc.kp) < 1e-3 and 0 < _f(tc.Ap) < 1e-5
        dl = flint.arb("1e-12")
        side = [(tc.kp - k) * tc.plain("Po", k) for k in (tc.kp - dl, tc.kp + dl)]
        assert abs(_f((side[0] + side[1]) / 2 - tc.Ap)) < 1e-6 * _f(tc.Ap)


def test_t0_identity_ties_sources_and_weights(p2, monkeypatch):
    m, r = p2.tc.r2_identity()
    assert abs(_f(m - r)) < 1e-60
    bad = dict(t0.TWEIGHTS)
    bad["Fo"] = t0.TWEIGHTS["Fo"] * flint.fmpq(11, 10)
    monkeypatch.setattr(t0, "TWEIGHTS", bad)
    m, r = p2.tc.r2_identity()
    assert abs(_f(m - r)) > 1


def test_k0_guard_of_the_t_part(p2):
    tc = p2.tc
    with tc._ctx():
        plain = sum((tc.plain(L, flint.arb(0)) for L in ("Po", "Do", "Fo")), flint.arb(0))
        ident = sum((tc.mixed0(L) for L in ("Po", "Do", "Fo")), flint.arb(0))
        assert abs(_f(plain - ident)) < 0.02 and abs(_f(ident)) > 20


def test_assembly_of_the_three_terms(p2):
    with p2.tc._ctx():
        k = flint.arb(10)
        parts = p2.parts(k)
        pt, st_ = p2.tc.total(k)
        pw, sw = p2.wc.total(k)
        assert _f(parts["L2"]) == -5.0
        assert abs(_f(parts["T"] - 3 * k * k / 10 * (pt + st_))) < 1e-60
        assert abs(_f(parts["W"] + k * k / 5 * (pw + sw))) < 1e-60
        assert abs(_f(p2.value(k) - parts["T"] - parts["L2"] - parts["W"])) < 1e-60


def test_large_k_rows_approach_the_basis_constants(p2):
    c = p2.constants_N()
    with p2.tc._ctx():
        dev = {}
        for name in ("10000", "100000"):
            k = pl3.kval(name)
            kp3 = k * p2.value(k)
            dev[name] = (_f(kp3 / (k * k) - c["G3"]), _f((kp3 - c["G3"] * k * k) / k - c["F3"]))
    assert abs(dev["100000"][0]) < 1e-4 and abs(dev["100000"][1]) < 1e-3
    assert 8 < dev["10000"][0] / dev["100000"][0] < 12 and 8 < dev["10000"][1] / dev["100000"][1] < 12
    assert -0.1 < _f(c["G3"]) < 0 and 1 < _f(c["F3"]) < 3
    assert abs(_f(p2.f3_ypp()) - 2.08) < 0.01
