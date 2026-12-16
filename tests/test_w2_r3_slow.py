"""Slow tests for task R3 (W2), run 5: one row of the E'_A table recomputed from scratch
(helium/w2/ea_prime.py; a three-dimensional quadrature over about a million points)."""
import json
import pathlib
import sys

import pytest

pytestmark = pytest.mark.slow

ROOT = pathlib.Path(__file__).resolve().parents[1]
W2 = ROOT / "helium" / "w2"
sys.path.insert(0, str(W2))


def test_ea_prime_row_recomputed():
    """Omega = 4, order 6, log_rule: the committed row is reproduced; the plain sum from the same
    vector b equals the row of the plain-only code path with H5's rule to the quadrature's accuracy
    (the two rules differ only by extra panels at the nuclei)."""
    import ea_prime as ea

    stored = json.loads((W2 / "ea_prime_23S.json").read_text())
    row = [r for r in stored["rows"] if (r["omega"], r["quadrature_n"], r["rule"]) == (4, 6, "log")][0]
    new = ea.ea_prime_regularized(4, n=6, prec=512, rule="log", log=lambda *a: None)
    for key in ("EA_prime_plain", "EA_prime_transformed", "smooth_second_order", "Q_f", "Q_g", "H_A_prime"):
        assert float(new[key]) == pytest.approx(float(row[key]), rel=1e-9, abs=1e-9), key
    assert new["N"] == row["N"] == 48
    plain = [r for r in stored["plain_rows"] if (r["omega"], r["quadrature_n"]) == (4, 6)][0]
    assert float(new["EA_prime_plain"]) == pytest.approx(float(plain["EA_prime"]), abs=1e-6)
    # the pieces: transformed = second-order part - 2 <(Q - <Q>) f> + <(Q - <Q>) g>
    total = float(new["smooth_second_order"]) - 2 * float(new["Q_f"]) + float(new["Q_g"])
    assert total == pytest.approx(float(new["EA_prime_transformed"]), abs=1e-9)
    assert abs(new["norm_ratio"] - 1) < 1e-5 and abs(new["psi_g"]) < 1e-4
