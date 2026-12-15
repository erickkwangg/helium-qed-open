"""Task N6c, step 4 (part, checker): class T at alpha^6 by distance; checks the committed results and comparison."""

import json
import pathlib

D = pathlib.Path(__file__).resolve().parents[1] / "helium" / "derivation" / "n6c"


def test_committed_class_T():
    res = json.loads((D / "n6c_alpha6_T.json").read_text())
    for key in ("2^3S_Omega8", "2^3S_Omega10", "2^3P_Omega8", "2^3P_Omega10"):
        assert abs(res[key]["norm_rel"]) < 1e-12
        assert abs(res[key]["model"] / res[key]["model_exact"] - 1) < 1e-9
    assert abs(res["2^3S_Omega8"]["T_near"] - 0.1098839) < 1e-6
    assert abs(res["2^3P_Omega8"]["T_far"] - 0.0222416) < 1e-6
    assert abs(res["2^3S_Omega8"]["ratio_near"]["10.0"] - 1.0019) < 1e-4
    assert max(abs(v) for v in res["convergence_2^3S_Omega8_NQ16"].values()) < 1e-8


def test_committed_comparison_with_p065e():
    rows = json.loads((D / "n6c_compare_T.json").read_text())["rows"]
    assert len(rows) == 26 and sum(r["agree"] for r in rows) == 24
    assert {r["item"] for r in rows if not r["agree"]} == {
        "2^3P <p1 r12^-2 p1> (PYP21 Table 4 as quoted)", "2^3P nearer current over model at R = 1.0"}


def test_committed_first_term_of_dHA_and_comparison():
    res = json.loads((D / "n6c_alpha6_A.json").read_text())
    for key in ("2^3S_Omega8", "2^3S_Omega10", "2^3P_Omega8", "2^3P_Omega10"):
        assert abs(res[key]["norm_rel"]) < 1e-12
        assert abs(sum(res[key]["parts"]) - res[key]["total"]) < 1e-12
    assert abs(res["2^3S_Omega8"]["total"] - 0.0313783) < 1e-6
    assert abs(res["2^3P_Omega8"]["total"] - 0.0182004) < 1e-6
    rows = json.loads((D / "n6c_compare_A.json").read_text())["rows"]
    assert len(rows) == 28 and all(r["agree"] for r in rows)
