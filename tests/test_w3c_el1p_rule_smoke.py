"""W3c run 124: rule HE2P-E1's job code (helium/checks/w3c/he_el1p_rule.py smoke; NOTES.md section 140) on a basis that is
not the rule's: C4's first few functions with Phi(2), all 52 nodes, written to a temporary folder, never a rule row
(about 40 s, so slow)."""
import os
import sys

import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, os.path.abspath(HERE))

import he_el1p_rule as r  # noqa: E402

pytestmark = pytest.mark.slow


def test_smoke_job_code(tmp_path):
    """The rule's job code on C4's first few functions with Phi(2), all 52 nodes, panel files merged (about 40 s)."""
    pwf, pver, est, g = r.smoke(out_dir=str(tmp_path))
    assert g["g3"][1] is True and pwf["k0"] == pver["S"]["k0"]
    assert len(pwf["rows"]) == 52 and all(len(pver[L]["rows"]) == 52 for L in r.CH)
    assert sorted(os.listdir(tmp_path)) == sorted(
        [f"C4_{p}_phi2{t}.json" for p in ("pwf", "verS", "verPe", "verDe") for t in ("", "_P0P1P2X")])
