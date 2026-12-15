"""Tests for N2 run 7's assembly of T_N(2^3S) (helium/derivation/n2/n2_tn_assembly.py). Exploratory (D-007)."""

import pathlib
import re
import sys

import mpmath as mp

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "derivation" / "n2"))
import n2_tn_assembly as A  # noqa: E402


def test_pieces_are_read_from_the_committed_outputs():
    ps = A.pieces()
    assert len(ps) == 6
    vals = [v for (_, v, _) in ps]
    # the five earlier pieces as their runs recorded them (TASKS.md N2, runs 1-6)
    for v, ref, tol in zip(vals[:5], ("0.221706", "0.28926765", "0.001148335178", "0.0291969", "0.0013172"),
                           ("1e-9", "1e-9", "1e-12", "1e-9", "1e-9")):
        assert abs(v - mp.mpf(ref)) < mp.mpf(tol)
    assert -0.0003 < vals[5] < -0.0002
    assert all(u >= 0 for (_, _, u) in ps)


def test_committed_assembly_output_matches_the_sum():
    ps = A.pieces()
    TN = mp.fsum(v for (_, v, _) in ps)
    uN = mp.fsum(u for (_, _, u) in ps)
    text = (ROOT / "helium" / "derivation" / "n2" / "n2_tn_assembly_output.txt").read_text()
    m = re.search(r"^T_N = (\S+)  \(u (\S+);", text, re.M)
    assert m
    assert abs(mp.mpf(m.group(1)) - TN) < mp.mpf("1e-7") and abs(mp.mpf(m.group(2)) - uN) < mp.mpf("1e-4")
    # far above the polynomial window, close to the model window (the reading in NOTES.md 9.4)
    assert TN - mp.mpf("0.33") > 100 * uN
    assert abs(TN - mp.mpf("0.54")) < 3 * uN
    assert "T_SE lies between them: True" in text
