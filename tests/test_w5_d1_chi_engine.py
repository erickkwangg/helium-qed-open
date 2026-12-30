"""Tests of W5 stage D1 part 2, step 1 (helium/w5/d1_chi_engine.py): the engine for chi of delta H_3 (NOTES 45b),
checked on the one-loop vertex against D1's committed form factors (d1_form_factors.json, a Feynman-parameter route).
The rerun of the whole script is marked slow; the other tests are fast."""

import json
import pathlib
import shutil
import subprocess
import sys

import mpmath as mp
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))
import d1_chi_engine as eng  # noqa: E402

EPS = sp.Symbol("epsilon")


def load(name):
    return json.loads((W5 / name).read_text())


def sym(x):
    return sp.sympify(x, locals={"epsilon": EPS})


def test_committed_values_and_checks():
    r = load("d1_chi_engine.json")
    assert r["all_checks_pass"] and all(r["checks"].values()) and len(r["checks"]) == 6
    assert all(r["solve_flags"].values())
    d1 = load("d1_form_factors.json")["exact_in_eps"]
    for n in (1, 2):
        assert sp.simplify(sym(r["F1_minus_F1_0_exact"][f"Q^{n}"]) - sym(d1["F1"][f"Q^{n}"])) == 0, n
    for n in (0, 1, 2):
        assert sp.simplify(sym(r["F2_exact"][f"Q^{n}"]) - sym(d1["F2"][f"Q^{n}"])) == 0, n
    # a second look at the stored forms: Schwinger's 1/2 at eps = 0, F1's slope pole -1/6, F1(0) = -dZ2 on shell
    assert sp.limit(sym(r["F2_exact"]["Q^0"]), EPS, 0) == sp.Rational(1, 2)
    slope = sp.series(sym(r["F1_minus_F1_0_exact"]["Q^1"]), EPS, 0, 1).removeO()
    assert sp.expand(slope - (-sp.Rational(1, 8) - 1 / (6 * EPS))) == 0
    f10 = sp.series(sym(r["F1_0_unrenormalized_exact"]), EPS, 0, 1).removeO()
    assert sp.expand(f10 - (1 + sp.Rational(3, 4) / EPS)) == 0
    assert sp.expand(f10 - sym(load("d1_form_factors.json")["F1_0_unrenormalized"])) == 0
    # the controls the script records must differ from the targets
    assert sp.simplify(sym(r["negative_controls"]["wrong_sign_of_2kP_on_F1_Q^1"]) - sym(d1["F1"]["Q^1"])) != 0
    assert sp.simplify(sym(r["negative_controls"]["D=4_in_contractions_on_F2_Q^0"]) - sym(d1["F2"]["Q^0"])) != 0


def test_J_against_gamma_functions():
    """The rational J(a, b)/Gamma(1 + eps) against the Gamma-function closed form, numerically at two eps."""
    mp.mp.dps = 30
    for e in (mp.mpf("0.137"), mp.mpf("-0.311")):
        Dn = 4 - 2 * e
        for a in range(-2, 3):
            for b in range(1, 7):
                closed = (mp.gamma(a + b - Dn / 2) * mp.gamma(Dn - 2 * a - b)
                          / (mp.gamma(b) * mp.gamma(Dn - a - b) * mp.gamma(1 + e)))
                ours = mp.mpf(str(sp.N(eng.J(a, b).subs(eng.eps, sp.Float(str(e), 30)), 30)))
                assert abs(ours - closed) < mp.mpf("1e-20") * max(1, abs(closed)), (a, b, e)
    assert eng.J(1, 0) == 0 and eng.J(0, -1) == 0  # scaleless


def test_trace_identities_in_D():
    """D-dimensional identities that the D = 4 matrix check cannot see."""
    Dd = eng.D
    v = lambda n: ("v", n)  # noqa: E731
    i = lambda n: ("i", n)  # noqa: E731
    # Tr(gamma^mu gamma_mu) = 4 D
    assert sp.expand(eng.trace((i("m"), i("m"))) - 4 * Dd) == 0
    # gamma^mu a gamma_mu = (2 - D) a
    assert sp.expand(eng.trace((i("m"), v("t"), i("m"), v("k"))) - (2 - Dd) * 4 * eng.kt) == 0
    # gamma^mu a b gamma_mu = 4 a.b - (4 - D) a b, so its trace is 4 D a.b
    assert sp.expand(eng.trace((i("m"), v("t"), v("k"), i("m"))) - 4 * Dd * eng.kt) == 0
    # gamma^mu a b c gamma_mu = -2 c b a + (4 - D) a b c, traced with d
    a, b, c, d = "t", "k", "z", "k"
    dot = eng.vdot

    def tr4(w, x, y, z):
        return 4 * (dot(w, x) * dot(y, z) - dot(w, y) * dot(x, z) + dot(w, z) * dot(x, y))

    expect = -2 * tr4(c, b, a, d) + (4 - Dd) * tr4(a, b, c, d)
    assert sp.expand(eng.trace((i("m"), v(a), v(b), v(c), i("m"), v(d))) - expect) == 0
    # interleaved pairs: gamma^mu gamma^nu gamma_mu gamma_nu = (2 - D) D, trace 4 (2 - D) D
    assert sp.expand(eng.trace((i("m"), i("n"), i("m"), i("n"))) - 4 * (2 - Dd) * Dd) == 0


@pytest.mark.slow
def test_rerun_reproduces_committed_files(tmp_path):
    for f in ("d1_chi_engine.py", "d1_form_factors.json"):
        shutil.copy(W5 / f, tmp_path / f)
    subprocess.run([sys.executable, str(tmp_path / "d1_chi_engine.py")], check=True, cwd=tmp_path,
                   capture_output=True)
    for f in ("d1_chi_engine.json", "d1_chi_engine_output.txt"):
        assert (tmp_path / f).read_text() == (W5 / f).read_text(), f
