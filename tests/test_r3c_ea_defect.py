"""R3c (blind checker), run 3: tests of helium/checks/r3c/ea_defect.py (the cusp-defect term of E'_A's b).

Known answers come from the exactly representable triplet of hydrogen-like orbitals for Z = 2,
Psi = 1s(1) 2s(2) - 2s(1) 1s(2), 1s = e^{-2r}, 2s = (1 - r) e^{-r}: both orbitals obey the nuclear cusp
condition, so the defect g0 = (Z + d/d r1) Psi at r1 = 0 vanishes identically, and
pi Z <Psi|delta(r1)|Psi> = (Z/4) <4 pi delta(r1)> = (2/4) * 18 = 9 for the normalized Psi
(the value 18 is the known answer of tests/test_r3c_ops.py).
"""
import json
import math
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import ea_defect  # noqa: E402
import run_ea  # noqa: E402


def product_state_file(tmp_path):
    n1s = 4 * math.pi * 2 / 4 ** 3
    n2s = 4 * math.pi * (2 / 2 ** 3 - 2 * 6 / 2 ** 4 + 24 / 2 ** 5)
    d = {"state": "test", "Z": 2, "omega": 1, "kind": "test", "N": 2, "energy": "0",
         "xSx": repr(n1s * n2s / math.pi ** 2),          # 2 pi^2 xSx = <Psi|Psi> = 2 n1s n2s
         "primitives": [[0, 0, 0, "2", "1"], [0, 1, 0, "2", "1"]], "x": ["1", "-1"]}
    p = tmp_path / "state.json"
    p.write_text(json.dumps(d))
    return str(p)


def test_defect_vanishes_for_exact_cusp(tmp_path):
    path = product_state_file(tmp_path)
    D, delta, probe = ea_defect.defect(path)
    assert np.max(np.abs(D)) < 1e-15 * np.max(np.abs(delta))
    for v in probe.values():
        assert v == pytest.approx(2.0, abs=1e-15)


def test_delta_part_known_value(tmp_path):
    path = product_state_file(tmp_path)
    D, delta, probe = ea_defect.defect(path)
    with open(path) as fh:
        d = json.load(fh)
    norm = 2 * math.pi ** 2 * float(d["xSx"])
    x = np.array([1.0, -1.0]) / math.sqrt(norm)
    assert float(x @ delta) == pytest.approx(9.0, rel=1e-13)


def test_defect_nonzero_for_wrong_cusp(tmp_path):
    """Control that can fail: a 1s exponent 2.1 breaks the cusp, and then g0(rho) = -0.1 * 2s(rho)."""
    path = product_state_file(tmp_path)
    d = json.loads(open(path).read())
    d["primitives"] = [[0, 0, 0, "21/10", "1"], [0, 1, 0, "21/10", "1"]]
    open(path, "w").write(json.dumps(d))
    rho = np.array([0.3, 0.6, 2.5], dtype=np.longdouble)
    v, d1 = ea_defect.at_nucleus(d["primitives"], rho)
    x = np.array([1, -1], dtype=np.longdouble)
    g0 = 2 * (x @ v) + x @ d1
    # Psi(0, rho) = 2s(rho) - e^{-2.1 rho}, d1 = -2.1 * 2s(rho) + 2 e^{-2.1 rho} (2s'(0) = -2)
    s2 = (1 - rho) * np.exp(-rho)
    expect = 2 * (s2 - np.exp(-2.1 * rho)) + (-2.1 * s2 + 2 * np.exp(-2.1 * rho))
    assert np.allclose(np.asarray(g0, float), np.asarray(expect, float), rtol=1e-15, atol=1e-17)
    assert np.min(np.abs(np.asarray(expect, float))) > 1e-3


def test_at_nucleus_against_run_ea_derivatives():
    """phi_k and d phi_k/d r1 at r1 = 0 against run_ea.basis_scalars at r1 = 1e-13 (same functions)."""
    prims = [[0, 2, 1, "5/2", "4/5"], [1, 0, 2, "10", "4/5"], [0, 0, 3, "40", "4/5"], [1, 1, 0, "2560", "4/5"],
             [2, 0, 1, "5/2", "4/5"]]
    rho = np.array([0.05, 0.7, 3.0], dtype=np.longdouble)
    v, d1 = ea_defect.at_nucleus(prims, rho)
    run_ea.DT = np.longdouble
    P = run_ea.prim_arrays(prims)
    r1 = np.full(3, np.longdouble("1e-13"))
    f, f1 = run_ea.basis_scalars(P, len(prims), r1, rho, rho)[:2]
    run_ea.DT = np.float64
    scale = np.max(np.abs(np.asarray(f, float))) + np.max(np.abs(np.asarray(f1, float)))
    assert np.max(np.abs(np.asarray(v - f, float))) < 1e-10 * scale
    assert np.max(np.abs(np.asarray(d1 - f1, float))) < 1e-8 * scale
