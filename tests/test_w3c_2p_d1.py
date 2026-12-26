"""W3c run 76: appendix A's printed D1 for 2³P, first-order averages (helium/checks/w3c/he_2p_d1.py; NOTES.md section 91).
Blind to the lead. The determinant check is exact against he_d1_product's closed forms; the shared-state check ties the
new averages to run 44's he_2p_d2 output."""
import os
import sys

import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_2p_d1 as t  # noqa: E402

pytestmark = pytest.mark.slow          # about 40 s


def test_determinant_terms_equal_the_exact_product_terms():
    res = t.determinant_check(2)
    for k, v in res["diffs"].items():
        assert abs(v) < 1e-12 * max(1.0, abs(res["doubled"][k])), k
    assert res["e4fac"] == res["e4fac_exact"] == 10
    # the p delta p term on the determinant, exact: (b) keeps the 2p electron's Z^6/64, no projection adds 1s's Z^6/2
    assert res["pdp"]["(b) l1 = 0"] == 1 and res["pdp"]["no projection"] == 33
    for k, v in res["sing"].items():
        if k == "r1m3 (c2, K/N)":
            assert v[0] == 0 and abs(v[1] - res["av"]["d0"]) < 1e-12
        else:
            assert all(abs(c) < 1e-12 for c in v), k


def test_shared_omega_2_against_run_44():
    res = t.shared(2)
    av = res["av"]
    # run 44's he_2p_d2_output.txt, omega 2 (the same x1_parts on the same state)
    assert abs(av["r1m2"] - 4.016336432096) < 1e-11
    assert abs(av["r1m2_r2m1"] - 1.196197083833) < 1e-11 and abs(av["r1m2_rm1"] - 1.109101512409) < 1e-11
    assert abs(res["X1"] - (-239.1839170630)) < 1e-9
    # sum_m |Phi^m|^2 is symmetric under exchange: <r1^-1 r2^-2> = <r1^-2 r2^-1>
    assert abs(av["r1m1_r2m2"] - av["r1m2_r2m1"]) < 1e-12 * av["r1m2_r2m1"]
    for k, v in res["sing"].items():
        if k != "r1m3 (c2, K/N)":
            assert all(abs(c) < 1e-12 for c in v), k
    assert abs(res["sing"]["r1m3 (c2, K/N)"][1] - av["d0"]) < 1e-12 * av["d0"]
    assert res["m4_check"] == 0                     # Phi at r1 = 0 as he_2p_b2.at_nucleus has it (exact)
    assert 0 < res["pdp"]["(b) l1 = 0"] < res["pdp"]["no projection"]
