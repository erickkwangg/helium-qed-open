"""Tests of W5 run 12, stage D6 part 2: E_1, E_3, E_4, E_7 + E_8, E_15, E_16 (helium/w5/d6_e1_e16.py) and their
comparison with PYP21r (helium/w5/compare_d6c.py)."""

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

import compare_d6c  # noqa: E402
import d6_e1_e16 as d62  # noqa: E402
import d6_e9_e11 as d6  # noqa: E402

KAP = d6.KAP


def test_engine_reproduces_breit_and_fermi_contact():
    kin = d62.kin(3)
    P1, P2, q = kin[:3]
    q2 = d62.dot(q, q)
    si, ss = d62.exchange("conv", 1, "conv", 1, 0, 3, kin)
    assert sp.simplify(si + (d62.dot(P1, P2) - d62.dot(P1, q) * d62.dot(P2, q) / q2) / q2) == 0 and ss == 0
    si, ss = d62.exchange("mag", 1, "mag", 1, 0, 3, kin)
    assert si == 0 and ss == sp.Rational(-1, 12)


def test_lower_retardation_orders_cancel_between_time_orderings():
    kin = d62.kin(3)
    assert d62.both("mag", KAP, "mag", 1, 1, 3, kin) == (0, 0)
    assert d62.both("so_perp", 1, "mag", KAP, 0, 3, kin) == (0, 0)


def test_rows_in_d3_reproduce_the_committed_table():
    ours = json.loads((W5 / "d6_e1_e16.json").read_text())
    assert ours["all_checks_pass"] is True and all(ours["checks"].values())
    kin = d62.kin(3)
    P1, P2, q = kin[:3]
    for name, parts in d62.ROWS.items():
        tsi, tss = 0, 0
        for (kA, cA, kB, cB, n) in parts:
            si, ss = d62.both(kA, cA, kB, cB, n, 3, kin)
            tsi, tss = tsi + si, tss + ss
        osi, oss = compare_d6c.ours_kernel(ours["per_row_over_e2_kappa_in_d"][name], 3)
        assert sp.simplify(sp.cancel(tsi - KAP * osi)) == 0
        assert sp.simplify(sp.cancel(tss - KAP * oss)) == 0


def test_maxwell_identity_and_hermiticity_control():
    assert d62.maxwell_check()
    kin = d62.kin(3)
    P1, P2, q = kin[:3]
    assert not d62.hermitian(KAP * d62.dot(q, P1), q)
    assert d62.hermitian(KAP * d62.dot(q, P1) * d62.dot(q, P2) / d62.dot(q, q), q)


def test_comparison_in_d3_and_a_negative_control():
    ours = json.loads((W5 / "d6_e1_e16.json").read_text())
    pk = compare_d6c.printed_kernels(3)
    for name, (psi, pss) in pk.items():
        osi, oss = compare_d6c.ours_kernel(ours["per_row_over_e2_kappa_in_d"][name], 3)
        assert sp.simplify(sp.cancel(KAP * osi - psi)) == 0 and sp.simplify(sp.cancel(KAP * oss - pss)) == 0
    # negative control: a change of E_4's integrand the size of a wrong 1/d for its 1/(d - 1) is detected in d = 4
    pk4 = compare_d6c.printed_kernels(4)
    osi, oss = compare_d6c.ours_kernel(ours["per_row_over_e2_kappa_in_d"]["E4"], 4)
    assert sp.simplify(sp.cancel(KAP * oss - pk4["E4"][1])) == 0
    P1, P2, q, p1, p1f, p2, p2f = d62.kin(4)
    q2 = d62.dot(q, q)
    perp = lambda i, j: (1 if i == j else 0) - q[i] * q[j] / q2  # noqa: E731
    wrong = -sum(perp(i, j) * p2f[i] * p2[j] for i in range(4) for j in range(4)) * q2 * (sp.Rational(1, 4) - sp.Rational(1, 3))
    delta = (KAP / 16) / 4 * wrong / q2
    assert sp.simplify(sp.cancel(KAP * oss - (pk4["E4"][1] + delta))) != 0


def test_committed_comparison_output():
    res = json.loads((W5 / "compare_d6c.json").read_text())
    assert res["n_equal"] == res["n_rows"] == 31
    assert all(r["result"] == "equal" for r in res["rows"])


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_cited_source_lines():
    assert compare_d6c.check_sources(os.environ["W5_SOURCES"]) == []


@pytest.mark.slow
def test_whole_script_rerun(tmp_path):
    for f in ("d6_e1_e16.py", "d6_e9_e11.py", "d6_e14.py", "d1_form_factors.json"):
        shutil.copy(W5 / f, tmp_path / f)
    r = subprocess.run([sys.executable, str(tmp_path / "d6_e1_e16.py")], cwd=tmp_path, capture_output=True, text=True,
                       timeout=1200)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    new = json.loads((tmp_path / "d6_e1_e16.json").read_text())
    old = json.loads((W5 / "d6_e1_e16.json").read_text())
    assert new["per_row_over_e2_kappa_in_d"] == old["per_row_over_e2_kappa_in_d"]
    assert new["H_alpha2"] == old["H_alpha2"]


def test_eq_EH_blocks_from_the_sum_of_our_rows():
    import compare_d6d
    acc, rows, (P1, P2, q) = compare_d6d.our_alpha2_block()
    (psp, psf), (pssp, pssf) = compare_d6d.printed_alpha2_block(P1, P2, q)
    for o, p in ((acc["si"][0], psp), (acc["si"][1], psf), (acc["ss"][0], pssp), (acc["ss"][1], pssf)):
        assert sp.simplify(sp.cancel(o - p)) == 0
    # negative control: leaving out H_15 + H_16 breaks the spin-independent finite part
    new = json.loads((W5 / "d6_e1_e16.json").read_text())["H_alpha2"]
    drop = 0
    for name in ("E15", "E16"):
        a, _ = compare_d6c.ours_kernel({k: v["eps0"] for k, v in new[name].items()}, 3)
        drop += a
    assert sp.simplify(sp.cancel(acc["si"][1] - drop - psf)) != 0
    res = json.loads((W5 / "compare_d6d.json").read_text())
    assert res["n_equal"] == res["n_rows"] == 8


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_cited_source_lines_of_eq_EH():
    import compare_d6d
    assert compare_d6d.check_sources(os.environ["W5_SOURCES"]) == []
