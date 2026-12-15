"""Task N1c (checker), part 1: fast re-checks of the class-by-class derivation and of its identity
with the printed potential (arXiv:1007.1440v1 eq. ION-ALL). The full run is
helium/derivation/n1c/n1c_derivation.py; its committed output is checked at the end."""

import importlib.util
import json
import pathlib

import mpmath as mp
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "helium" / "derivation" / "n1c" / "n1c_derivation.py"

_dps_at_import = mp.mp.dps
_spec = importlib.util.spec_from_file_location("n1c_derivation", SCRIPT)
d = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(d)
mp.mp.dps = _dps_at_import


@pytest.fixture(autouse=True)
def _restore_mpmath_precision():
    # the script's functions set mp.mp.dps; restore it so later test files keep their own precision
    old = mp.mp.dps
    yield
    mp.mp.dps = old


def test_time_orderings():
    _, s_ct = d.ct_orderings()
    assert sp.simplify(s_ct + 2 / (d.w + d.om)) == 0
    rows, s_t = d.t_orderings()
    assert len(rows) == 3
    t_br = d.f / (2 * d.w) * s_t
    _, s_ss = d.ss_orderings()
    tss = sp.simplify(t_br + d.f * s_ss)
    assert sp.simplify(tss + d.f * d.om * d.omp / ((d.w + d.om) * (d.w + d.omp) * (d.om + d.omp))) == 0


def test_xi_identities():
    pf, v = d.xi_identity([d.w, d.om, d.omp], 1)
    assert pf and sp.simplify(v - 1 / ((d.w + d.om) * (d.w + d.omp) * (d.om + d.omp))) == 0
    pf, v = d.xi_identity([d.om, d.omp], 0)
    assert pf and sp.simplify(v - 1 / (d.om * d.omp * (d.om + d.omp))) == 0


def test_kernel_identity_and_printed_form():
    y = d.y
    assert sp.simplify(sp.expand(d.K_TSS + 2 * d.K_CT - d.K_TOT)) == 0
    x = d.xs
    A = x**-2 - 5 * x**-4 + 3 * x**-6
    B = 2 * x**-3 - 6 * x**-5
    at_iy = sp.simplify((sp.exp(2 * sp.I * x) * (A + sp.I * B)).subs(x, sp.I * y) + sp.exp(-2 * y) * d.Ppoly / y**6)
    assert at_iy == 0


def test_mellin_values_numeric():
    mp.mp.dps = 30
    q = lambda name, g: mp.quad(lambda t: g(d.kernel_num(name, t), t), [0, 1, 10, mp.inf])
    assert abs(q("CT", lambda k, t: (k + mp.mpf(1) / 2) / t**2) - mp.mpf(1) / 3) < 1e-15
    assert abs(q("CT", lambda k, t: k) + 2) < 1e-15
    assert abs(q("TSS", lambda k, t: k / t**2) - mp.mpf(1) / 2) < 1e-15
    assert abs(q("TSS", lambda k, t: k) - mp.mpf(5) / 4) < 1e-15
    assert abs(q("SSY", lambda k, t: k) - mp.mpf(3) / 2) < 1e-15


def test_printed_equals_classes_numeric():
    mp.mp.dps = 30
    rho = mp.mpf(1)
    vp = d.printed_real_k(rho)
    vi = d.tot_imag(rho)
    vc = d.tss_imag(rho) + d.ct_imag(rho)
    assert abs(vp / vi - 1) < 1e-20
    assert abs(vc / vi - 1) < 1e-15


def test_committed_output():
    data = json.loads((ROOT / "helium" / "derivation" / "n1c" / "n1c_derivation.json").read_text())
    assert data["all_pass"] is True
    assert data["limits"]["total_alpha3_R3"] == "-7/(6*pi)"
    assert data["combination"]["J_SS"] == "3/2"
