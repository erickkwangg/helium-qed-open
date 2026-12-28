"""W3c run 125: rule HE2P-EL (E_L of helium 2³P = E_L1 + E_L2 + E_L3; helium/checks/w3c/he_elp.py, NOTES.md section 141).

Only the pieces that do not form the sum: the combination and the readings on synthetic parts, guard gC on the stored
records, gA's line test, the parsers of the stored 2³S and He+ outputs, and part_el2 (E_L2 of 2³P, rule HE2P-E2, pushed
in run 49). Nothing here calls part_el1 or part_el3, whose rows do not exist yet. About 1 s.
"""
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_elp  # noqa: E402


def fake_parts():
    """Three synthetic parts in each rule's own integral, with each rule's own u term names."""
    parts = {}
    for i, p in enumerate(he_elp.ORDER):
        terms = {t: mp.mpf(j + 1) / 100 for j, t in enumerate(he_elp.TERMS[p])}
        parts[p] = {"I": mp.mpf(100 * (i + 1)), "u_terms": terms, "guards": True, "text": "",
                    "phi": {6: mp.mpf(10 * (i + 1)), 7: mp.mpf(10 * (i + 1)) + mp.mpf("0.5")}}
    parts["E_L2"]["phi"][5] = parts["E_L2"]["phi"][6] - 1
    parts["E_L3"]["phi"][5] = parts["E_L3"]["phi"][6] + 2
    return parts


def test_combine_is_the_sum_with_u_added_linearly():
    mp.mp.dps = 30
    parts = fake_parts()
    c = he_elp.combine(parts)
    f = he_elp.prefactors()
    want = f["E_L1"] * 100 + f["E_L2"] * 200 + f["E_L3"] * 300
    assert abs(c["E_L"] - want) < mp.mpf("1e-25")
    u = mp.fsum(f[p] * mp.fsum(parts[p]["u_terms"].values()) for p in he_elp.ORDER)
    assert abs(c["u"] - u) < mp.mpf("1e-25")
    assert abs(c["u_phi"] + c["u_rest"] - c["u"]) < mp.mpf("1e-25")
    for p in he_elp.ORDER:
        assert c["u_phi_parts"][p] == f[p] * parts[p]["u_terms"][he_elp.PHI_TERM[p]]
        assert he_elp.PHI_TERM[p] in he_elp.TERMS[p]


def test_combine_refuses_other_term_names():
    parts = fake_parts()
    parts["E_L3"]["u_terms"]["u_new"] = mp.mpf(1)
    with pytest.raises(AssertionError):
        he_elp.combine(parts)
    parts = fake_parts()
    del parts["E_L1"]["u_terms"]["u_sep"]
    with pytest.raises(AssertionError):
        he_elp.combine(parts)


def test_readings_on_synthetic_steps():
    import he_el
    mp.mp.dps = 30
    parts = fake_parts()
    r = he_elp.readings(parts)
    f = he_elp.prefactors()
    assert set(r["steps"]["E_L1"]) == {7}
    assert abs(r["steps"]["E_L2"][6] - f["E_L2"]) < mp.mpf("1e-25")
    assert abs(r["steps"]["E_L3"][6] + 2 * f["E_L3"]) < mp.mpf("1e-25")
    assert abs(r["D7"] - mp.fsum(f[p] * mp.mpf("0.5") for p in he_elp.ORDER)) < mp.mpf("1e-25")
    assert abs(r["twice_D7"] - 2 * abs(r["D7"])) < mp.mpf("1e-25")
    u23, _ = he_el.u_psi({p: (r["steps"][p][6], r["steps"][p][7]) for p in ("E_L2", "E_L3")})
    assert r["u_psi_23"] == u23
    assert abs(r["he_el_23_plus_phi1"] - u23 - f["E_L1"] * parts["E_L1"]["u_terms"]["u_phi"]) < mp.mpf("1e-25")


def test_gc_on_the_stored_records():
    """The records present at the rule's push: Phi(5) of E_L2 and E_L3, Phi(6) and Phi(7) of all three parts."""
    spread, ok = he_elp.same_phi()
    assert ok
    assert spread[5][1] == ["E_L2", "E_L3"]
    assert spread[6][1] == ["E_L1", "E_L2", "E_L3"] and spread[7][1] == ["E_L1", "E_L2", "E_L3"]
    assert all(s < he_elp.GC_TOL for s, _, _ in spread.values())


def test_gc_fails_on_a_different_phi_or_a_missing_part():
    e = mp.mpf("-2.1331641893939099159927")
    good = {5: [("E_L2", "a", e), ("E_L3", "b", e)], 6: [(p, p, e) for p in he_elp.ORDER],
            7: [(p, p, e) for p in he_elp.ORDER]}
    assert he_elp.same_phi(good)[1]
    bad = dict(good)
    bad[7] = [("E_L1", "x", e + mp.mpf("1e-15")), ("E_L2", "y", e), ("E_L3", "z", e)]
    assert not he_elp.same_phi(bad)[1]
    miss = dict(good)
    miss[6] = [("E_L2", "y", e), ("E_L3", "z", e)]
    assert not he_elp.same_phi(miss)[1]


def test_lines_in():
    assert he_elp.lines_in("a\n\n  b", "x\na\n  b\n")
    assert not he_elp.lines_in("a\nc", "a\nb")
    assert not he_elp.lines_in("", "a")
    assert not he_elp.lines_in("a", None)


def test_parsers_of_the_stored_2S_and_hion_outputs():
    s3 = he_elp.triplet_s()
    assert s3["E_L"] == (mp.mpf("-804.351733"), mp.mpf("0.922"))
    assert s3["E_L1"][0] == mp.mpf("-45.1304443") and s3["E_L3"][1] == mp.mpf("0.847")
    he = he_elp.hion()
    assert set(he) == {"E_L1", "E_L2", "E_L3", "E_L"}


def test_part_el2_reproduces_its_stored_output():
    """gA and gB for E_L2 of 2³P (rule HE2P-E2, applied in run 49), and its Phi rows on r2."""
    p = he_elp.part_el2()
    assert p["guards"]
    assert he_elp.lines_in(p["text"], he_elp.stored(he_elp.STORED["E_L2"]))
    assert set(p["u_terms"]) == set(he_elp.TERMS["E_L2"])
    assert mp.nstr(p["I"], 12) == "752.338448666"
    assert set(p["phi"]) == {5, 6, 7}
    assert mp.nstr(p["phi"][6] - p["phi"][5], 4) == "-1.742" and mp.nstr(p["phi"][7] - p["phi"][6], 4) == "1.569"


def test_main_on_synthetic_parts_labels_them_and_fails_gA():
    out = he_elp.main(parts=fake_parts(), synthetic=True, show=False)
    assert out["lines"][0].startswith("SYNTHETIC PARTS, NOT HELIUM")
    assert not out["guards"]["gA"] and out["guards"]["gB"] and out["guards"]["gC"]
    assert any("exploratory" in line for line in out["lines"])
    c = he_elp.combine(fake_parts())
    assert abs(out["E_L"] - c["E_L"]) < mp.mpf("1e-20") and abs(out["u"] - c["u"]) < mp.mpf("1e-20")


def test_rule_text():
    doc = he_elp.__doc__
    assert "FIXED AND PUSHED BEFORE main() WAS FIRST RUN" in doc
    for name in he_elp.STORED.values():
        assert name in doc
    assert "added linearly" in doc and "gC" in doc


def test_part_el1_and_part_el3_glue_on_synthetic_outputs(monkeypatch):
    """The plumbing of part_el1 and part_el3, which cannot run on real rows yet: part_el1 on the output of rule
    HE2P-E1's own synthetic pipeline (he_el1p_rule.fake, synthetic records, no helium row), part_el3 on stubs of
    he_el3p's functions. Then all three parts through the rule's arithmetic, labelled synthetic."""
    import contextlib
    import io
    import he_el1p_rule as r1
    import he_el3p as r3
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        out, _ = r1.fake(show=True)
    text = buf.getvalue()
    assert text.startswith("SYNTHETIC")
    monkeypatch.setattr(r1, "value", lambda: (print(text, end=""), out)[1])
    p1 = he_elp.part_el1()
    assert set(p1["u_terms"]) == set(he_elp.TERMS["E_L1"])
    assert set(p1["phi"]) == {6, 7} and p1["I"] == out["I1"]
    assert p1["text"] == text and p1["guards"] == bool(out["passed"])
    u3 = {t: mp.mpf(1) / 1000 for t in he_elp.TERMS["E_L3"]}
    monkeypatch.setattr(r3, "helium", lambda: (print("rule HE2P-E3 stub"), (mp.mpf(-2500), u3, {"g1": True}))[1])
    monkeypatch.setattr(r3, "load", lambda s: ({}, [], {"set": s}))
    monkeypatch.setattr(r3, "constants", lambda om, which="rule": om)
    monkeypatch.setattr(r3, "estimate", lambda rows, c, poles=(), window=None: {"I3": mp.mpf(-2500) + c})
    p3 = he_elp.part_el3()
    assert p3["phi"] == {5: -2495, 6: -2494, 7: -2493} and p3["guards"] and p3["I"] == -2500
    assert p3["text"].strip() == "rule HE2P-E3 stub"
    res = he_elp.main(parts={"E_L1": p1, "E_L2": he_elp.part_el2(), "E_L3": p3}, synthetic=True, show=False)
    assert res["lines"][0].startswith("SYNTHETIC")
    assert set(res["readings"]["steps"]["E_L1"]) == {7} and set(res["readings"]["steps"]["E_L3"]) == {6, 7}
    f = he_elp.prefactors()
    want = f["E_L1"] * out["I1"] + f["E_L2"] * parts_i2() + f["E_L3"] * (-2500)
    assert abs(res["E_L"] - want) < mp.mpf("1e-20")


def parts_i2():
    return he_elp.part_el2()["I"]
