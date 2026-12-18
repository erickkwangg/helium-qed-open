"""R3c (blind checker), run 31: rule EI-1's arithmetic (ei_rule1.apply, NOTES.md 8bw) on made-up points with a known limit: the
value lies within u of it, and the guards stop the rule when a direction misbehaves. No helium number."""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import ei_rule1  # noqa: E402

A, B, W, DG, NZ = 1.25, 0.03, 0.01, 1e-6, 1e-10
E41 = 0.0891852


def made_up(**over):
    F = {m: A + B / m ** 2 for m in ei_rule1.MS}
    P = {f"F{m}": (F[m], NZ) for m in ei_rule1.MS}
    for m in (12, 13):
        for k in (0, 1, 2, 3, 5):
            P[f"F{m}_D{k}"] = (F[m] + W * (0.25 ** k - 0.25 ** 4), NZ)
        P[f"G{m}"] = (F[m] + DG, NZ)
    P["F10_D0"] = (F[10] + W * (1 - 0.25 ** 4) + 1e-6, NZ)
    s1, rpsi = 2e-5, 0.3
    P["S12_R10"] = (F[10] - rpsi * s1, NZ)           # s2 = F10 - S12_R10 = rpsi s1
    P["S10_R10"] = (P["S12_R10"][0] - s1, NZ)
    P["Q4"], P["Q5"] = (0.5, NZ), (0.5 + 1e-7, NZ)
    P["first"] = (ei_rule1.E4 + 1e-6, E41 + 1e-5)
    P["store b rel"] = (1e-14, 0.0)
    P.update(over)
    limit = A - W * 0.25 ** 4 + DG + rpsi * s1 * rpsi / (1 - rpsi)
    return P, limit


def test_value_within_u_of_the_limit():
    P, limit = made_up()
    out = ei_rule1.apply(P, E41)
    assert out["outcome"] == "value", out
    assert out["m*"] == 13
    assert abs(out["V"] - limit) < out["u"], (out["V"], limit, out["u"])
    assert out["u"] < 1e-3


def test_noisy_13_falls_back_to_12():
    P, limit = made_up(F13=(A + B / 169, 1e-5))             # above G1_MAX (1e-6)
    out = ei_rule1.apply(P, E41)
    assert out["m*"] == 12 and out["outcome"] == "value"
    assert abs(out["V"] - limit) < out["u"]


def test_guards_stop_the_rule():
    P, _ = made_up(first=(ei_rule1.E4, E41 + 2e-4))            # F1 off by more than G2B_MAX
    assert ei_rule1.apply(P, E41)["outcome"] == "no value: G2 first order failed"
    P, _ = made_up(F13_D5=(A + B / 169 - 0.2, NZ))             # depth ratio wild (m* = 13 here)
    assert "G4 depth" in ei_rule1.apply(P, E41)["outcome"]
    P, _ = made_up(Q5=(0.5 + 1e-3, NZ))
    assert "G6 quadrature" in ei_rule1.apply(P, E41)["outcome"]
    P, _ = made_up()
    del P["Q5"]
    assert ei_rule1.apply(P, E41)["outcome"] == "no value: a point is missing"


def test_trials_rereads_the_trial_files(tmp_path, monkeypatch):
    """Run 32: `trials` adds the trial points to the points file as `points` does, and keeps the other rows."""
    import json
    monkeypatch.setattr(ei_rule1, "OUT", str(tmp_path))
    (tmp_path / "ei_rule1_points.json").write_text(json.dumps({"points": {"F8": [1.0, 1e-9], "Q4": [0.4, 1e-9]}}))
    for f, d, nz in (("ei_trial1_10_8.json", 1.1, 2e-9), ("ei_trial1_8_6.json", 0.5, 3e-9),
                     ("ei_trial1_8_6_ladder5.json", 0.6, 4e-9)):
        (tmp_path / f).write_text(json.dumps({"point": {"d": d, "g": 7.0}, "noise_d": nz}))
    ei_rule1.trials()
    rows = json.loads((tmp_path / "ei_rule1_points.json").read_text())["points"]
    assert rows == {"F8": [1.0, 1e-9], "Q4": [0.5, 3e-9], "S10_R10": [1.1, 2e-9], "Q5": [0.6, 4e-9]}
