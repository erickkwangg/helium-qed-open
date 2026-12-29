"""Tests of W5 run 13, stage D6 part 4: E_5 + E_6 and the kappa part of E_12 (helium/w5/d6_e5_e6.py) and
their comparison with PYP21r (helium/w5/compare_d6e.py)."""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import compare_d6e  # noqa: E402
import d6_e5_e6 as d64  # noqa: E402
import d6_e9_e11 as d6  # noqa: E402

R = sp.Rational
CA, CB = d64.CA, d64.CB


def _exchange(d, va, vb):
    k = d6.vec("k", d)
    G = d6.vec("G", d)
    o1, o2, si = d64.exchange0(lambda kv: va(G, kv), lambda kv: vb(G, kv), k, d)
    return k, G, o1, o2, si


def test_fermi_contact_and_equal_time_orderings():
    for d in (3, 4):
        k, G, o1, o2, si = _exchange(d, lambda G, kv: d64.mag(1, kv, d), lambda G, kv: d64.mag(1, kv, d))
        assert si == (0, 0)
        assert sp.simplify(o1 + o2 + R(1, 4 * d)) == 0
        assert sp.simplify(o1 - o2) == 0


def test_seagull_magnetic_exchange_is_ca_cb_over_8d():
    for d in (3, 5):
        k, G, o1, o2, si = _exchange(d, lambda G, kv: d64.seagull(CA, G, d), lambda G, kv: d64.mag(CB, kv, d))
        form = sp.I * sum(a * b for a, b in zip(G, k)) / sum(x * x for x in k)
        assert si == (0, 0)
        assert sp.simplify(sp.cancel((o1 + o2) / form) - CA * CB / (8 * d)) == 0


def test_negative_control_wrong_seagull_sign_is_seen():
    d = 3
    k, G, o1, o2, _ = _exchange(d, lambda G, kv: d64.seagull(-CA, G, d), lambda G, kv: d64.mag(CB, kv, d))
    form = sp.I * sum(a * b for a, b in zip(G, k)) / sum(x * x for x in k)
    assert sp.simplify(sp.cancel((o1 + o2) / form) - CA * CB / (8 * d)) != 0


def test_ddim_integrals():
    assert d64.gauss_check()
    d = d64.DSYM
    assert sp.simplify(sp.gammasimp(d64.f2_convolution(d) / d64.f2_direct(d)) - 1) == 0
    # at d = 3: F.F -> -e^4 q/16, i.e. -pi^2 alpha^2 q
    assert sp.simplify(sp.expand_func(d64.f2_convolution(sp.Integer(3))) + R(1, 16)) == 0


def test_committed_output():
    ours = json.loads((W5 / "d6_e5_e6.json").read_text())
    assert ours["all_checks_pass"] is True and all(ours["checks"].values())
    h = ours["H"]
    assert h["H5+H6"]["sigma1.sigma2 (alpha/pi) {[Z alpha r1/r1^3]_eps.[alpha r/r^3]_eps + (1<->2)}"]["eps0"] == "-1/16"
    assert h["H5+H6"]["sigma1.sigma2 pi alpha^3 g(eps) q^(1-2eps)"]["eps0"] == "-1/8"
    assert h["H12 (kappa part)"]["(alpha/pi) {[(Z alpha)^2/r1^4]_eps + (1<->2)}"]["eps0"] == "1/16"
    assert ours["F.F_momentum_space"]["g0"] == "1"


def test_printed_kernel_in_d4_and_a_negative_control():
    ours = json.loads((W5 / "d6_e5_e6.json").read_text())
    Xd = sp.sympify(ours["exchange_coefficient_over_e2"]["X(d)"], locals={"c_a": CA, "c_b": CB, "d": d64.DSYM})
    kap = compare_d6e.KAP
    ours_kernel = -sp.expand(Xd.subs({CA: 1 + 2 * kap, CB: 1 + kap})).coeff(kap, 1) * kap
    pk = compare_d6e.printed_line1(4)
    assert sp.simplify(pk - ours_kernel.subs(d64.DSYM, 4)) == 0
    # a seagull with kappa (instead of 2 kappa) would give 2 kappa, not 3 kappa: detected
    wrong = -sp.expand(Xd.subs({CA: 1 + kap, CB: 1 + kap})).coeff(kap, 1) * kap
    assert sp.simplify(pk - wrong.subs(d64.DSYM, 4)) != 0


def test_committed_comparison_output():
    res = json.loads((W5 / "compare_d6e.json").read_text())
    assert res["n_equal"] == res["n_rows"] == 17
    assert all(r["result"] == "equal" for r in res["rows"])


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_cited_source_lines():
    assert compare_d6e.check_sources(os.environ["W5_SOURCES"]) == []


def test_whole_script_rerun(tmp_path):
    for f in ("d6_e5_e6.py", "d6_e1_e16.py", "d6_e9_e11.py", "d6_e14.py", "d1_form_factors.json"):
        shutil.copy(W5 / f, tmp_path / f)
    r = subprocess.run([sys.executable, str(tmp_path / "d6_e5_e6.py")], cwd=tmp_path, capture_output=True, text=True,
                       timeout=600)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    new = json.loads((tmp_path / "d6_e5_e6.json").read_text())
    old = json.loads((W5 / "d6_e5_e6.json").read_text())
    assert new["H"] == old["H"] and new["exchange_coefficient_over_e2"] == old["exchange_coefficient_over_e2"]


def test_eq_EH_Z2r4_and_cross_blocks_from_our_rows():
    import compare_d6f
    n2, cr, ss = compare_d6f.our_blocks()
    eps = compare_d6f.EPS
    assert sp.simplify(n2 - (R(11, 48) - 1 / (3 * eps))) == 0
    assert sp.simplify(cr - (R(-11, 24) + 2 / (3 * eps))) == 0
    assert ss == R(-1, 16)
    # negative control: without E_5 + E_6 the sigma1.sigma2 part of the cross block would be 0, not -1/16
    assert ss != 0
    res = json.loads((W5 / "compare_d6f.json").read_text())
    assert res["n_equal"] == res["n_rows"] == 6


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_cited_source_lines_of_the_block_check():
    import compare_d6f
    assert compare_d6f.check_sources(os.environ["W5_SOURCES"]) == []
