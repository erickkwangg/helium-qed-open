"""Tests for task X1, step 4 (helium/derivation/a7-nonradiative/x1/assemble.py).

They check the d = 3 Fourier transforms against direct numerical integration, that the assembled
b1, b2 totals have no 1/eps pole, and that the committed output is what assemble.py prints.
"""

import importlib.util
import pathlib
import sys

import mpmath as mp
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
X1 = ROOT / "helium" / "derivation" / "a7-nonradiative" / "x1"


def load(name):
    sys.path.insert(0, str(X1))
    spec = importlib.util.spec_from_file_location(name, X1 / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


asm = load("assemble")


def test_fourier_transforms_numerically():
    # int d^3q/(2pi)^3 e^{iq.r} f(q) = (1/(2 pi^2 r)) int_0^oo dq q sin(q r) f(q)
    ft0, ft1 = asm.fourier_d3()
    mp.mp.dps = 20
    for rv in (mp.mpf("0.7"), mp.mpf(2)):
        f0 = lambda q: mp.sin(q * rv) / q  # noqa: E731
        f1 = lambda q: mp.sin(q * rv) * mp.log(q) / q  # noqa: E731
        # [0, 1] separately: quadosc alone mishandles the ln q singularity at q = 0
        num0 = (mp.quad(f0, [0, 1]) + mp.quadosc(f0, [1, mp.inf], omega=rv)) / (2 * mp.pi**2 * rv)
        num1 = (mp.quad(f1, [0, 1]) + mp.quadosc(f1, [1, mp.inf], omega=rv)) / (2 * mp.pi**2 * rv)
        v0 = sp.N(ft0.subs(asm.r, sp.Float(str(rv), 30)), 25)
        v1 = sp.N(ft1.subs({asm.r: sp.Float(str(rv), 30), asm.lnr: sp.log(sp.Float(str(rv), 30))}), 25)
        assert abs(num0 - mp.mpf(str(v0))) < 1e-15
        assert abs(num1 - mp.mpf(str(v1))) < 1e-15


def test_assembly(tmp_path):
    res = asm.main(tmp_path / "assemble_output.txt")
    for key in ("b1", "b2"):
        assert res["total"][key].coeff(asm.eps, -1) == 0
        assert sp.simplify(res["total"][key] - asm.PYP20_TOTAL[key]) == 0
    assert res["contact"].coeff(asm.eps, -1) == 0
    assert res["coefficient"] == sp.Rational(88, 45)
    assert res["constant"] == -sp.Rational(193, 165)
    assert res["remainder"] == 0


def test_committed_output_matches_a_fresh_run(tmp_path):
    committed = (X1 / "assemble_output.txt").read_text()
    asm.main(tmp_path / "assemble_output.txt")
    assert (tmp_path / "assemble_output.txt").read_text() == committed
