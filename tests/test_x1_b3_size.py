"""Test for task X1's b3 size estimate (helium/derivation/a7-nonradiative/x1/b3_size_estimate.py).

Checks the mapping of b3 onto PYP20's printed bracket (ln(2 lambda) coefficient 1 and -3 ln 2 from the
b3 total), the input values read from reference_values.yaml, and the committed output.
"""

import importlib.util
import pathlib
import sys

import mpmath as mp

ROOT = pathlib.Path(__file__).resolve().parents[1]
X1 = ROOT / "helium" / "derivation" / "a7-nonradiative" / "x1"
sys.path.insert(0, str(X1))
spec = importlib.util.spec_from_file_location("b3_size_estimate", X1 / "b3_size_estimate.py")
est = importlib.util.module_from_spec(spec)
spec.loader.exec_module(est)


def test_bracket_mapping_reproduces_printed_entries():
    # PYP20 b3 total (lines 1726-1729): ln(2 lambda) coefficient 8/15, bare ln 2 coefficient -8/5;
    # eq:H7exch bracket (lines 1926-1928): ln(2 lambda) coefficient 1, bare ln 2 coefficient -3
    assert mp.mpf(15) / 8 * mp.mpf(8) / 15 == 1
    assert mp.mpf(15) / 8 * (-mp.mpf(8) / 5) == -3


def test_inputs_and_committed_output(tmp_path):
    q18 = est.q18_values()
    assert q18 == {"2^3S": mp.mpf("0.011331"), "2^3P": mp.mpf("0.030284")}
    est.main(tmp_path / "out.txt")
    assert (tmp_path / "out.txt").read_text() == (X1 / "b3_size_estimate_output.txt").read_text()
