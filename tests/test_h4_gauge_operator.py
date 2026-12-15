"""Tests for task H4, item (iv), step 3 (helium/derivation/a7-nonradiative/x1/h4_gauge_operator.py).

They check the one-photon gauge remainder as an operator, W_L + W_S - V_C = y X + X y + y B y, on
random matrices (several E', its consequences for nested and reducible orderings and for the
energy slope, and controls that must fail), the same identity in X1's kernel engine order by order
in 1/kappa (and that the engine check can fail), the leading three-body content of X, the
explicit mixed two-photon class by multilinear Rayleigh-Schroedinger perturbation theory (zero,
with separately nonzero longitudinal, scalar and counterterm parts, for three seeds; every control
fails), its split into orderings with a photon in flight, reducible orderings and normalization
terms (run 7), that too many position labels are refused, and that the committed output is what
the script prints (about 40 seconds).
"""

import importlib.util
import pathlib
import re

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
X1 = ROOT / "helium" / "derivation" / "a7-nonradiative" / "x1"


def load(name):
    spec = importlib.util.spec_from_file_location(name, X1 / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


g = load("h4_gauge_operator")


def test_operator_identity_and_consequences_on_random_matrices():
    res = g.matrix_checks()
    for name, val in res.items():
        if name.startswith("control"):
            assert val > 1e-2, (name, val)
        elif "central difference" in name:
            assert val < 1e-6, (name, val)       # step 1e-5
        else:
            assert val < 1e-12, (name, val)      # includes (c) with the exact derivative
    assert sum(1 for n in res if n.startswith("control")) == 4
    assert sum(1 for n in res if n.startswith("identity")) == 3
    assert sum(1 for n in res if n.startswith("(c)")) == 2


def test_operator_identity_in_the_engine_low_orders():
    rows = g.engine_identity(mmax=4)
    assert [r[0] for r in rows] == [1, 2, 3, 4]
    assert all(r[1] > 0 for r in rows)          # groups exist (no vacuous pass)
    assert all(r[2] == 0 for r in rows), rows   # every group kernel vanishes
    assert sum(r[3] for r in rows) > 0          # Z-linear groups are among them


def test_engine_check_can_fail():
    assert all(r[2] > 0 for r in g.engine_identity(mmax=3, metric=+1))
    rows = g.engine_identity(mmax=3, n_over_kappa=False)
    assert [r[2] > 0 for r in rows] == [False, True, False]
    # inconsistent position labels for W_L's resolvent y's are caught from 1/kappa^4 on
    rows = g.engine_identity(mmax=4, labels="misplaced")
    assert [r[2] > 0 for r in rows] == [False, False, False, True]


def test_engine_identity_with_one_shared_transfer():
    rows = g.engine_identity(mmax=4, labels="single")
    assert all(r[1] > 0 and r[2] == 0 for r in rows), rows


def test_three_body_content_of_x():
    rows = {m: (nw, degs, s2) for m, nw, degs, s2 in g.x_three_body(mmax=4)}
    assert rows[2][0] == 0                      # X's leading term has no V_N
    assert rows[3][1] == [0]                    # 2 V_N rho_1 rho2b / kappa^3: no s-dependence
    assert rows[4][1] == [0, 2]
    assert [str(v) for v in rows[4][2]] == ["-s.s/(2*kappa**4)"]


def test_mixed_class_vanishes_and_controls_fail():
    for seed, j in ((1, 2), (2, 0), (3, 5)):
        E = g.mixed_sector(seed=seed, jstate=j)
        parts = [g.mixed_sector(seed=seed, jstate=j, **kw)[g.FULL]
                 for kw in (dict(use_S=0.0, counterterm=0.0), dict(use_L=0.0, counterterm=0.0),
                            dict(use_L=0.0, use_S=0.0))]
        scale = max(abs(p) for p in parts)
        assert min(abs(p) for p in parts) > 0.1     # each part separately nonzero
        assert abs(sum(parts) - E[g.FULL]) < 1e-10 * scale   # linear in photon 1's type
        assert abs(E[g.FULL]) < 1e-12 * scale, (seed, j)
        assert abs(E[frozenset({"11", "12"})]) < 1e-12
    for kw in (dict(seagull=0.5), dict(seagull=0.0), dict(metric=1.0), dict(counterterm=0.0),
               dict(reducible=False), dict(random_L=True), dict(commuting_potential=False)):
        assert abs(g.mixed_sector(**kw)[g.FULL]) > 1e-2, kw


def test_split_of_the_mixed_class():
    """Run 7: reducible orderings R = -<X W2 + W2 X> + 2<X><W2>, normalization terms
    N = -2<X><W2>, orderings with a photon in flight I = +<X W2 + W2 X>. The product term is not
    small, so its cancellation between R and N is a real check, and a wrong metric breaks R."""
    rows = [(n, v) for n, v in g.split_checks() if not isinstance(v, str)]
    assert len(rows) == 3 * 6 + 1
    for name, val in rows:
        if "product term" in name or name.startswith("control"):
            assert val > 1e-2, (name, val)
        else:
            assert val < 1e-12, (name, val)


def test_too_many_position_labels_are_refused():
    n = len(g.TLAB)
    with pytest.raises(ValueError):
        g._labels(n + 1, "position")
    with pytest.raises(ValueError):
        g.engine_identity(mmax=n + 2)
    with pytest.raises(ValueError):
        g.x_three_body(mmax=n + 3)
    assert g._labels(n + 1, "single") == ("t",) * (n + 1)


ROUND_OFF = 1e-12
_NUMBER = re.compile(r"[-+]?\d+\.\d+e[-+]\d+")


def _mask_round_off(text):
    """Replace double-precision residuals (|x| < 1e-12) by a marker.

    Their last digits depend on the machine's BLAS and CPU, so the committed
    output cannot match them exactly everywhere (CI found 5.8e-16 against
    5.6e-16). Every other character must still match.
    """
    return _NUMBER.sub(lambda m: "<round-off>" if abs(float(m.group())) < ROUND_OFF else m.group(), text)


def test_committed_output(tmp_path):
    out = tmp_path / "out.txt"
    g.main(path=out)
    got = out.read_text()
    want = (X1 / "h4_gauge_operator_output.txt").read_text()
    assert _mask_round_off(got) == _mask_round_off(want)
    # A residual must stay a residual: masking may not hide a real change.
    assert got.count("e-") == want.count("e-")
