"""Tests of helium/w3/el2_tail_hydrogen.py (W3b run 3, exploratory): the one-electron known-answer test of the
p-wave coalescence mechanism behind el2_tail_form.py's two electron-electron coefficients. No published number is used."""
import json
import math
import pathlib
import sys

import numpy as np
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W3 = ROOT / "helium" / "w3"
sys.path.insert(0, str(W3))
import el2_tail_hydrogen as th  # noqa: E402


def test_hydrogen_analog_prediction_and_map():
    pred = th.predicted()
    assert sp.simplify(pred["K"] + 4 * sp.sqrt(2) * sp.pi * th.Zs / 3) == 0
    assert sp.simplify(pred["p3"] + 4 * sp.sqrt(2) * sp.pi * th.Zs**2 / 3) == 0
    for mapped, own in th.map_to_two_electrons().values():
        assert sp.simplify(mapped - own) == 0


def test_hydrogen_analog_channels():
    assert all(th.cartesian_checks().values())
    for which in ("K", "p3"):
        ch = th.channels(which)
        assert all(ch["checks"].values())
    # the delta functions: (1/2) K a -> (2/3) a/r gives (4 pi/3); (1/2) grad lap psi -> -(2 Z/3) a/r gives -(4 pi Z/3)
    assert sp.simplify(th.channels("K")["delta"] - 4 * sp.pi / 3) == 0
    assert sp.simplify(th.channels("p3")["delta"] + 4 * sp.pi * th.Zs / 3) == 0


def test_thomas_solves_a_tridiagonal_system():
    rng = np.random.default_rng(3)
    n = 50
    lower, upper = rng.normal(size=n), rng.normal(size=n)
    diag = 5 + rng.random(n)
    m = np.diag(diag) + np.diag(lower[1:], -1) + np.diag(upper[:-1], 1)
    rhs = rng.normal(size=n)
    assert np.allclose(th.thomas(lower, diag, upper, rhs), np.linalg.solve(m, rhs), rtol=1e-12, atol=1e-12)


def test_hydrogen_analog_values_and_limit():
    stored = json.loads((W3 / "el2_tail_hydrogen.json").read_text())
    assert all(stored["checks"].values())
    for which in ("K", "p3"):
        a = stored["analogs"][which]
        # one k recomputed on the coarser grid
        y = math.sqrt(1e4) * th.t_of_k(which, 1e4, 1.0, n=20000)
        assert abs(y / a["y"]["10000.0"] - 1) < 1e-6
        # the free fits approach the predicted limit, the last within 0.01 %; y itself is still 0.2 to 0.5 % away at 1e7
        rel = [abs(f["relative"]) for f in a["fits"]]
        assert rel[-1] < 1e-4 and rel[0] < 5e-3
        assert abs(a["predicted"] + 4 * math.sqrt(2) * math.pi / 3) < 1e-12
    g = stored["logarithm"]
    assert abs(g["K_direct"]["gamma_by_fit"][-1] + 1.5) < 0.02 and abs(g["p3_cross"]["gamma_by_fit"][-1] + 0.5) < 0.005


def test_three_p_state_has_the_same_limit_and_logarithm():
    """The 3p state: the same form at the nucleus, another shape further out. Its checks ((H_l - E) g_l = X g_l with
    its own h and E) pass, the free fits reach the same predicted limit, and the fitted coefficient of the logarithm
    is the 2p state's (the reading of NOTES.md 41f)."""
    for which in ("K", "p3"):
        assert all(bool(v) for v in th.channels(which, "3p")["checks"].values())
    stored = json.loads((W3 / "el2_tail_hydrogen.json").read_text())
    for which, piece in (("K", "K_direct"), ("p3", "p3_cross")):
        a3 = stored["analogs_3p"][which]
        assert a3["checks_pass"] and abs(a3["fits"][-1]["relative"]) < 1e-4
        g2 = stored["logarithm"][piece]["gamma_by_fit"]
        g3 = [f["gamma"] for f in a3["fits"]]
        assert all(abs(x - y) < 0.01 for x, y in zip(g2, g3))
    y = math.sqrt(1e4) * th.t_of_k("K", 1e4, 1.0, n=20000, state="3p")
    assert abs(y / stored["analogs_3p"]["K"]["y"]["10000.0"] - 1) < 1e-6
