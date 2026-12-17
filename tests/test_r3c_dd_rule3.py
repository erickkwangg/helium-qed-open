"""R3c (blind checker), run 29: rule DD-3 (NOTES.md 8bm). The rule on made-up points gives a value with the parts it states, and
no value when the real input error is too large, a store of a rebuilt state differs by more than its limit, a new store fails
its checks, or the plain F'(14; 10) misses rule DD-1's ladder4q40 point; the store check of the new stores; the exact matrices
survive their save and reload."""
import json
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import dd_rule3  # noqa: E402
from test_r3c_dd_rule2 import _made_up  # noqa: E402


def _made_up3():
    P2, cons, ed2, dd1, vals = _made_up()
    cons2 = {"14 ladder4q30": dict(cons["14 ladder4q30"], **{"b vs dd store (norm-relative)": 7.7e-11,
                                                             "b1 vs dd store (norm-relative)": 3.3e-10,
                                                             "a of K[psi] vs ED-2 (relative)": 1.3e-10,
                                                             "ED-2 stores complete": True,
                                                             "k string vs dd store": True, "energy vs dd store": True})}
    P3 = {}
    shifts = {"F14_O8_m8": 2e-9, "F14_O9_m8": -3e-9, "F14_O10_m8": 4e-9, "F14_O10_m5": 1e-9, "F14_O10_m6": -1e-9,
              "F14_O10_m7": 1e-9}
    for om in range(4, 11):
        for name in ("m8", "psi8", "plain"):
            k = f"F14_O{om}_{name}"
            P3[k] = list(P2[k])
            P3[k][0] += shifts.get(k, 0.0)
            P3[k][1] = 1e-6                     # probe noise: reported, not used
    for m in (5, 6, 7):
        k = f"F14_O10_m{m}"
        P3[k] = list(P2[k])
        P3[k][0] += shifts[k]
    dd1["Fq14_O10"] = [P3["F14_O10_plain"][0] + 1e-13, 0.0, P3["F14_O10_plain"][2], 0.0]
    P3["F14_O10_plain"][1] = 1e-12
    P3["F14_O10_plain"][3] = 1e-12
    cons3 = {"energy strings": True, "k strings (cross, family)": True, "family strings": True, "quad strings": True,
             "functions = de_set(10) in order": True, "k string vs dd store": True, "energy vs dd store": True, "b ok": True}
    return P2, cons2, P3, cons3, ed2, dd1, vals, shifts


def test_rule_on_made_up_points():
    P2, cons2, P3, cons3, ed2, dd1, vals, shifts = _made_up3()
    out = dd_rule3.apply(P2, cons2, P3, cons3, ed2, dd1)
    assert out["outcome"] == "value", out["guards"]
    assert out["V"] == pytest.approx(vals[10], rel=1e-14)
    e = max(abs(x) for x in shifts.values())
    assert out["parts"]["e (real input error)"] == pytest.approx(e, rel=1e-6)
    u_deg, u_m = 10 * 5e-7, 2 * 1e-8
    assert out["u"] == pytest.approx(u_deg + u_m + 2e-9 + 1e-12 + e, rel=1e-3)
    # the probe noise (1e-6 on the new points, larger than 0.1 u) is reported and does not stop the rule
    assert out["reported"]["probe noise of F'(14; 10; 8)"] == 1e-6


@pytest.mark.parametrize("what", ["e too large", "rebuilt state", "new store", "G7'", "old guard"])
def test_rule_fails(what):
    P2, cons2, P3, cons3, ed2, dd1, vals, shifts = _made_up3()
    if what == "e too large":
        P3["F14_O9_m8"][0] = P2["F14_O9_m8"][0] + 1e-6         # e = 1e-6 > 0.1 u
    elif what == "rebuilt state":
        cons2["14 ladder4q30"]["b1 vs dd store (norm-relative)"] = 2e-9
    elif what == "new store":
        cons3["b ok"] = False
    elif what == "G7'":
        dd1["Fq14_O10"][0] += 1e-9
    else:
        P2["F14_O11_m8"][0] = vals[10] + 8e-7                  # DD-2's G2' (the unseen check step grows)
    out = dd_rule3.apply(P2, cons2, P3, cons3, ed2, dd1)
    assert out["outcome"].startswith("no value"), out["guards"]


def test_consistency_new(monkeypatch):
    import ed_store
    z = np.load(os.path.join(dd_rule3.BV, "dd_single_14_de10_ladder4q40.npz"))
    monkeypatch.setattr(ed_store, "_energy", lambda m: str(z["energy"]))
    keys = [tuple(k) for k in json.loads(str(z["keys"]))]
    rng = np.random.default_rng(1)
    el = {"keys": keys, "b": z["b"] * (1 + 1e-10 * rng.standard_normal(len(keys))), "b1": np.array(z["b1"])}
    fam = json.dumps(ed_store.family(dd_rule3.JMAX))
    meta = {"energy": str(z["energy"]), "k": str(z["p_mean"]), "family": fam, "quad": "ladder4q40"}
    c = dd_rule3.consistency_new(el, meta, dict(meta))
    assert c["b ok"] and c["functions = de_set(10) in order"] and c["k string vs dd store"], c
    bad = dict(el, b1=z["b1"] * (1 + 1e-8 * rng.standard_normal(len(keys))))
    assert not dd_rule3.consistency_new(bad, meta, dict(meta))["b ok"]
    swapped = dict(el, keys=keys[1::-1] + keys[2:])
    assert not dd_rule3.consistency_new(swapped, meta, dict(meta))["functions = de_set(10) in order"]
    g5 = dd_rule3.g5_prime({}, dd_rule3.consistency_new(el, dict(meta, quad="ladder4q30"), dict(meta, quad="ladder4q30")))
    assert not g5["new 14 ladder4q40"]


def test_mats_roundtrip(tmp_path, monkeypatch):
    import de
    monkeypatch.setattr(dd_rule3, "CACHE", str(tmp_path))
    n, _ = dd_rule3.build_mats(2)
    basis, (H, S, K) = dd_rule3.load_mats(2)
    assert len(basis) == n
    H0, S0 = de.build_matrices(basis, 2)
    assert H == H0 and S == S0 and K == de.build_mp(basis)
