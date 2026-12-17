"""R3c (blind checker), run 14: tests of helium/checks/r3c/ed_rule2.py (rule ED-2 for E_D, NOTES.md 5ai) and of ed_store.py's
largest-degree option. The rule is checked on made-up points only (no real point is used); the input assembly on a small real
state with a coarse rule: stores split by degree and by damping, put together by function key, equal one store of everything."""
import json
import math
import os
import sys

import mpmath
import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import de  # noqa: E402
import ed_rule2 as r  # noqa: E402
import ed_store  # noqa: E402
import ops  # noqa: E402
from test_r3c_ebc_ladder import small_state  # noqa: E402

BASE = -0.0038
T = {5: -14.9e-6, 6: -6.5e-6, 7: -2.4e-6, 8: -0.99e-6, 9: -0.75e-6}
MU = {6: -0.24e-6, 7: -0.12e-6, 8: -0.0003e-6}


def made_up(T=T, MU=MU, **over):
    P = {}
    deg, x = {4: BASE}, BASE
    for o in (5, 6, 7, 8, 9):
        x += T[o]
        deg[o] = x
    for o in range(4, 10):
        P[f"F14_O{o}_m8"] = [deg[o], 1e-11, 0.99, 1.0]
    f = deg[9]
    P["F14_O9_m7"] = [f - MU[8], 1e-11, 0.99, 1.0]
    P["F14_O9_m6"] = [f - MU[8] - MU[7], 1e-11, 0.99, 1.0]
    P["F14_O9_m5"] = [f - MU[8] - MU[7] - MU[6], 1e-11, 0.99, 1.0]
    for o in range(4, 9):
        for m in range(1, 8):
            P[f"F14_O{o}_m{m}"] = [deg[o] + 1e-7 * (8 - m), 1e-11, 1.0, 1.0]
    f87 = P["F14_O8_m7"][0]
    P["F12_O8_m7"] = [f87 - 2e-9, 1e-11, 1.0, 1.0]
    P["F10_O8_m7"] = [f87 - 7e-9, 1e-11, 1.0, 1.0]
    P["Q10_O8_m7"] = [f87 - 7e-9 + 4e-15, 1e-11, 1.0, 1.0]
    P["F16_O8_m7"] = [f87 + 1e-9, 1e-11, 1.0, 1.0]
    P["F14_O10_m8"] = [f - 0.6e-6, 1e-10, 0.99, 1.0]
    P["F14_O9_m9"] = [f - 0.0001e-6, 1e-10, 0.99, 1.0]
    for p in (10, 12, 16):
        P[f"F{p}_O8_m5"] = [f87 + 2e-7, 1e-11, 1.0, 1.0]
    for k in ("14", "10", "10q40", "12", "16"):
        P[f"consistent_{k}"] = [1.0, 0.0, None, None]
    for k, val in over.items():
        P[k] = val
    E = {"trial6": {f"O{o}_m{m}": P[f"F14_O{o}_m{m}"][0] for o in range(4, 9) for m in range(1, 9)},
         "ED-1": {k: P[k][0] for k in ("F10_O8_m5", "F12_O8_m5", "F16_O8_m5", "F14_O9_m5")}}
    return P, E, f


def test_made_up_points_give_a_value_with_the_stated_parts():
    P, E, f = made_up()
    out = r.apply(P, E)
    assert out["outcome"] == "value", out
    rr = T[9] / T[8]
    geo = T[9] * rr / (1 - rr)
    q = math.log(rr) / math.log(8 / 9)
    pw = float(T[9] * mpmath.mpf(9) ** q * mpmath.zeta(q, 10))
    T_deg = pw if abs(pw) >= abs(geo) else geo
    assert out["T_deg"] == pytest.approx(T_deg, rel=1e-12)
    assert out["T_m"] == 0.0 and out["T_psi"] == 0.0               # no m extrapolation; s_max = 5e-9 <= 0.1 U_deg
    assert out["V"] == pytest.approx(f + T_deg, rel=1e-14)
    U = (2 * abs(T[9]) + abs(T_deg)) + 2 * max(abs(MU[7]), abs(MU[8])) + 2 * 5e-9 + 4e-15 + 1e-11
    assert out["u"] == pytest.approx(U, rel=1e-6)
    assert sum(out["u parts"].values()) == pytest.approx(out["u"], rel=1e-14)
    assert out["m steps"][8] == pytest.approx(MU[8], rel=1e-6) and out["degree steps"][9] == pytest.approx(T[9], rel=1e-9)


def _guard_case(name):
    """Made-up points on which exactly the named guard must fail (others may fail too)."""
    if name == "G5 degree":
        return made_up(T={**T, 9: -0.95e-6})                          # r = 0.96 > 8/9
    if name == "G4 m direction":
        return made_up(MU={6: -0.24e-6, 7: -0.20e-6, 8: -0.15e-6})    # |mu_8| > 0.5 * 0.24e-6
    P, E, f = made_up()
    f87 = P["F14_O8_m7"][0]
    if name == "G1 rounding":
        P["F14_O7_m8"][1] = 2e-8
    elif name == "G2 reproduction":
        E["trial6"]["O6_m3"] += 2e-12
    elif name == "G2 flag":
        P["consistent_10q40"] = [0.0, 0.0, None, None]
    elif name == "G2 ED-1":
        E["ED-1"]["F14_O9_m5"] -= 2e-12
    elif name == "G3 monotone":
        P["F14_O6_m8"][0] = P["F14_O5_m8"][0] + 1e-9
        E["trial6"]["O6_m8"] = P["F14_O6_m8"][0]
    elif name == "G6 quadrature":
        P["Q10_O8_m7"][0] = P["F10_O8_m7"][0] + 2e-8
    elif name == "G7 coefficient sums":
        P["F14_O9_m8"][3] = 0.85
    elif name == "G8 psi":
        P["F12_O8_m7"][0] = f87 + 2e-6                                # large psi steps of opposite sign
        P["F10_O8_m7"][0] = f87 - 1e-6
        P["Q10_O8_m7"][0] = f87 - 1e-6
    elif name == "G9 psi check":
        P["F16_O8_m7"][0] = f87 + 1e-5
    elif name == "G10 degree check":
        P["F14_O10_m8"][0] = f - 1.0e-6                               # larger than |t_9|
    elif name == "G11 m check":
        P["F14_O9_m9"][0] = f - 0.2e-6                                # larger than max(|mu_7|, |mu_8|)
    elif name == "G10 noise":
        P["F14_O10_m8"][1] = 1e-6
    return P, E, f


@pytest.mark.parametrize("case, guard", [
    ("G1 rounding", "G1 rounding"), ("G2 reproduction", "G2 reproduction"), ("G2 flag", "G2 reproduction"),
    ("G2 ED-1", "G2 reproduction"), ("G3 monotone", "G3 monotone"), ("G4 m direction", "G4 m direction"),
    ("G5 degree", "G5 degree"), ("G6 quadrature", "G6 quadrature"), ("G7 coefficient sums", "G7 coefficient sums"),
    ("G8 psi", "G8 psi"), ("G9 psi check", "G9 psi check"), ("G10 degree check", "G10 degree check"),
    ("G10 noise", "G10 degree check"), ("G11 m check", "G11 m check"),
])
def test_each_guard_can_fail(case, guard):
    P, E, _ = _guard_case(case)
    out = r.apply(P, E)
    assert out["outcome"].startswith("no value"), out
    assert out["guards"][guard] is False


def test_a_missing_point_gives_no_value():
    P, E, _ = made_up()
    del P["F14_O9_m9"]
    out = r.apply(P, E)
    assert out["outcome"] == "no value: a point is missing" and out["missing"] == ["F14_O9_m9"]


def test_b14_basis_extends_rule_ed1s_subsets_in_order():
    B = ed_store.keys(r.b14_basis())
    assert len(B) == 572
    assert B[:330] == ed_store.keys(ed_store.subset(0, 8))
    assert B[330:440] == ed_store.keys(ed_store.subset(9, 9))
    assert sorted(map(tuple, B)) == sorted(map(tuple, ed_store.keys(de.de_set(10, "5/2", "4/5"))))
    # for degree <= 9, de_set(10) gives ED-1's subsets in the same order
    assert ed_store.keys(ed_store.subset(0, 9, omega_max=10)) == ed_store.keys(ed_store.subset(0, 9))


@pytest.fixture(scope="module")
def small(tmp_path_factory):
    d = tmp_path_factory.mktemp("ed2")
    path = small_state(d)
    q = ops.rule(nR=4, nq=4, nr=6, graded0=12, q_levels=14)
    return d, path, q


def test_assembled_inputs_equal_one_store_of_everything(small, monkeypatch):
    d, path, q = small
    monkeypatch.setattr(ed_store, "OUT", str(d))
    monkeypatch.setattr(ed_store, "state_path", lambda m: path)
    whole = np.load(ed_store.store_ab(3, "q", 0, 2, 3, quad=q)[0])                   # degree <= 2, j <= 3, in one store
    pieces = [np.load(ed_store.store_ab(3, "q", 0, 1, 2, quad=q)[0]),                # degree <= 1, j <= 2
              np.load(ed_store.store_ab(3, "q", 0, 1, 3, quad=q, j0=3)[0]),          # degree <= 1, j = 3 (and b again)
              np.load(ed_store.store_ab(3, "q", 2, 2, 3, quad=q, omega_max=2)[0])]   # degree 2, j <= 3, from de_set(2)
    target = ed_store.keys(ed_store.subset(0, 1) + ed_store.subset(2, 2))           # not the order of the whole store
    (b, cols, beta), checks = r.assemble(target, pieces, 3)
    assert checks["complete"]
    assert checks["b disagreement (norm-relative)"] <= 1e-14 and checks["beta disagreement (relative)"] <= 1e-14
    wk = [tuple(k) for k in json.loads(str(whole["keys"]))]
    perm = [wk.index(tuple(k)) for k in target]
    ref_b, ref_cols, ref_beta = (np.asarray(whole["b"])[perm],
                                 np.array([np.asarray(whole[n])[j][perm] for j in range(3) for n in ("a_y", "a_z")]),
                                 np.asarray(whole["beta"]).reshape(-1))
    assert np.allclose(b, ref_b, rtol=1e-12, atol=0)
    assert np.allclose(cols, ref_cols, rtol=1e-12, atol=1e-300)
    assert np.allclose(beta, ref_beta, rtol=1e-12, atol=0)
    # a missing damping, or a store with a function outside the target, is not complete
    assert not r.assemble(target, pieces[:1] + pieces[2:], 3)[1]["complete"]
    assert not r.assemble(target[:-1], pieces, 3)[1]["complete"]
    # a store whose b disagrees is caught
    bad = dict(pieces[1])
    bad["b"] = np.asarray(bad["b"]) * (1 + 1e-12)
    assert r.assemble(target, [pieces[0], bad, pieces[2]], 3)[1]["b disagreement (norm-relative)"] > 1e-13


def test_alpha_sum_and_block_check(tmp_path):
    parts = [np.array([[1.0, 2.0], [2.5, 4.0]]), np.array([[0.5, 0.0], [0.5, 1.0]])]
    paths = []
    for i, a in enumerate(parts):
        paths.append(str(tmp_path / f"a{i}.npz"))
        np.savez(paths[-1], alpha=a)
    al, zs = r.alpha_sum(paths)
    assert np.array_equal(al, [[1.5, 2.5], [2.5, 5.0]]) and len(zs) == 2          # summed, then symmetrized
    assert r.block_rel(np.array([[1.0, 2.0, 9], [2.0, 4.0, 9], [9, 9, 9]]), np.array([[1.0, 2.0], [2.0, 4.0]])) == 0.0
    assert r.block_rel(np.array([[1.0, 2.0], [2.0, 4.0]]), np.array([[1.0, 2.0], [2.0, 4.0 * (1 + 1e-12)]])) > 1e-13
