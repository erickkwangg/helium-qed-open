"""R3c (blind checker), run 22: dq_pol.py's polarization of ops.py's quadratic forms (NOTES.md 8ai, step 1). Tiny made-up
states only (no helium value):
- every form is exactly quadratic: the polarized bilinear does not depend on the step t;
- the polarized <a|4 pi delta(r1)|b> equals recoil4.delta_bilinear, a direct bilinear on the same 1D rule;
- a control: a form made non-quadratic (divided by its own norm) changes with t;
- assemble() applies dQ = 2 [<psi|Q|phi> - <Q> <psi|phi>] / <psi|psi> and delta_M <Q> = -k <Q> + dQ.
"""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import dq_pol  # noqa: E402
import ops  # noqa: E402
import recoil4  # noqa: E402
from solver import hylleraas_set  # noqa: E402

pytestmark = pytest.mark.slow

OMEGA = 2


def _tiny():
    prims = [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in hylleraas_set(OMEGA, "2", "1", True)]
    rng = np.random.default_rng(7)
    ca = rng.standard_normal(len(prims))
    cb = 0.3 * rng.standard_normal(len(prims))
    return prims, ca, cb


def test_polarization_is_independent_of_t():
    prims, ca, cb = _tiny()
    q = recoil4.quad_rule("test")
    b1, qa = dq_pol.bilinear(prims, ca, cb, OMEGA, q, t=1.0)
    b2, _ = dq_pol.bilinear(prims, ca, cb, OMEGA, q, t=0.37)
    for k in b1:
        scale = max(abs(qa[k]), 1e-300)
        assert abs(b1[k] - b2[k]) <= 1e-11 * scale, (k, b1[k], b2[k])


def test_polarized_delta_equals_direct_bilinear():
    prims, ca, cb = _tiny()
    q = recoil4.quad_rule("test")
    b, _ = dq_pol.bilinear(prims, ca, cb, OMEGA, q, t=0.8)
    sa = recoil4.make_state(prims, ca, OMEGA)
    sb = recoil4.make_state(prims, cb, OMEGA)
    direct = recoil4.delta_bilinear(sa, sb)
    assert abs(b["Q1"] - direct) <= 1e-12 * abs(recoil4.delta_bilinear(sa, sa))


def test_control_non_quadratic_form_depends_on_t():
    prims, ca, cb = _tiny()
    q = recoil4.quad_rule("test")

    def normalized(c):
        st = recoil4.make_state(prims, c, OMEGA)
        return ops.expectation_values(st, q)["1/r"]          # q(f)/n(f): not a quadratic form
    vals = []
    for t in (1.0, 0.37):
        vals.append((normalized(ca + t * cb) - normalized(ca - t * cb)) / (4 * t))
    assert abs(vals[0] - vals[1]) > 1e-6 * abs(vals[0])


def test_assemble_formula():
    keys = {k: 0.0 for k in list(ops.NAMES) + list(dq_pol.DELTA_KEYS)}
    qa = dict(keys, norm=2.0, **{"1/r": 0.9, "Q1": 3.0})
    bab = dict(keys, norm=0.01, **{"1/r": 0.25, "Q1": 0.5})
    out = dq_pol.assemble(qa, bab, norm_exact=4.0, ov_exact=0.02)
    # 1/r is Q7 (k = 1): <Q> = 0.45, dQ = 2 (0.25 - 0.45 * 0.01)/2
    assert abs(out[7]["Q"] - 0.45) < 1e-15
    assert abs(out[7]["dQ"] - (0.25 - 0.45 * 0.01)) < 1e-15
    assert abs(out[7]["dMQ"] - (-0.45 + 0.25 - 0.0045)) < 1e-15
    # Q1 (k = 3) uses the exact norm and overlap: <Q> = 0.75, dQ = 2 (0.5 - 0.75 * 0.02)/4
    assert abs(out[1]["dQ"] - 2 * (0.5 - 0.015) / 4) < 1e-15
    assert abs(out[1]["dMQ"] - (-2.25 + 2 * (0.5 - 0.015) / 4)) < 1e-15
