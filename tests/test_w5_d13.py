"""Task W5, run 88, stage D13 (helium/w5/d13_ee_residual.py): the 1/r^2 and 1/r terms PT1's u leaves where the
electrons meet and at a nucleus, exact in SymPy. The fast tests redo single terms; the slow one reruns the file."""

import json
import pathlib
import sys

import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import d13_ee_residual as d13  # noqa: E402


def test_cusp_factors():
    assert d13.cusp_factor(1, 1, 1) == sp.Rational(1, 4)                 # relative motion -lap_r + 1/r, l = 1
    assert d13.cusp_factor(0, -d13.Zs, sp.Rational(1, 2)) == -d13.Zs     # -(1/2) lap - Z/r, l = 0
    assert d13.cusp_factor(1, -d13.Zs, sp.Rational(1, 2)) == -d13.Zs / 2
    assert d13.cusp_factor(2, 1, 1) == sp.Rational(1, 6)                 # a = 1/(2(l + 1))


def test_rays_are_unit_vectors():
    for n in d13.RAYS:
        assert sum(c**2 for c in n) == 1


def test_ee_p_wave_term_leaves_minus_half_n_cross_a_over_r():
    terms, _ = d13.ee_psi_terms()
    n = d13.RAYS[0]
    F, _, g = d13.ee_fields(terms["A_0"])
    got = [d13.laurent(F[j] - g[j], n)[:2] for j in range(3)]
    assert all(c2 == 0 for c2, _ in got)
    assert [c1 for _, c1 in got] == d13.predicted_ee("A_0", n, False) == [0, sp.Rational(-3, 7), sp.Rational(3, 14)]
    # -(1/2) (n x e_0) = -(1/2) (0, n_z, -n_y)
    assert d13.predicted_ee("A_0", n, False) == [0, -n[2] / 2, n[1] / 2]


def test_log_term_removes_the_ee_one_over_r_term():
    terms, _ = d13.ee_psi_terms()
    n = d13.RAYS[1]
    F, _, g = d13.ee_fields(terms["A_2"], with_log=True)
    for j in range(3):
        c2, c1, _ = d13.laurent(F[j] - g[j], n)
        assert c2 == 0 and c1 == 0


def test_cubic_term_gives_no_singular_term():
    terms, _ = d13.ee_psi_terms()
    F, _, g = d13.ee_fields(terms["C_xyz"])
    c2, c1, _ = d13.laurent(F[2] - g[2], d13.RAYS[2])
    assert c2 == 0 and c1 == 0


def test_nucleus_p_and_d_wave_terms():
    terms, _ = d13.nuc_psi_terms()
    n = d13.RAYS[1]
    F, _, g = d13.nuc_fields(terms["A_1"])
    c1 = [d13.laurent(F[j] - g[j], n)[1] for j in range(3)]
    assert c1 == d13.predicted_nuc("A_1", n) == [-d13.Zs / 3, 0, d13.Zs / 6]
    F, _, g = d13.nuc_fields(terms["B_zz"])
    c1 = [d13.laurent(F[j] - g[j], n)[1] for j in range(3)]
    assert c1 == d13.predicted_nuc("B_zz", n)
    F, _, g = d13.nuc_fields(terms["S"])
    assert all(d13.laurent(F[j] - g[j], n)[:2] == (0, 0) for j in range(3))


def test_committed_record():
    rec = json.loads(d13.OUT_JSON.read_text())
    assert rec["stage"] == "D13" and rec["all_as_derived"] is True
    assert rec["cusp"] == {"ee_p_wave": "1/4", "nucleus_s_wave": "-Z", "nucleus_p_wave": "-Z/2"}
    n_terms = {"ee": 7 * 3, "ee_log": 7 * 3, "nucleus": 6 * 3}
    for key, n in n_terms.items():
        assert len(rec[key]) == n and all(v["ok"] for v in rec[key].values())
        assert all(v["t^-2"] == ["0", "0", "0"] for v in rec[key].values())
    assert all(v["t^-1"] == ["0", "0", "0"] for v in rec["ee_log"].values())
    nonzero = {k for k, v in rec["ee"].items() if v["t^-1"] != ["0", "0", "0"]}
    assert nonzero == {f"A_{k} ray{r}" for k in range(3) for r in range(3)}
    assert "All coefficients as derived: True" in d13.OUT_TXT.read_text()


@pytest.mark.slow
def test_rerun_reproduces_the_committed_files(tmp_path, monkeypatch):
    monkeypatch.setattr(d13, "OUT_JSON", tmp_path / "d13.json")
    monkeypatch.setattr(d13, "OUT_TXT", tmp_path / "d13.txt")
    d13.main()
    assert (tmp_path / "d13.json").read_text() == (W5 / "d13_ee_residual.json").read_text()
    assert (tmp_path / "d13.txt").read_text() == (W5 / "d13_ee_residual_output.txt").read_text()
