"""Task R3 (W2), run 16: one small row of helium/w2/recoil_e6_vi.py from start to end (slow).
A tiny basis and coarse quadratures that mean nothing physically: the row checks itself.
"""

import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w2"))
import recoil_e6_vi as r6  # noqa: E402

pytestmark = pytest.mark.slow


def test_small_row_checks_itself():
    """Omega = 3 at orders 6 and 4: the two integration passes see the same norm, Q27 and <p^4>;
    Hellmann-Feynman holds (exact matrices, so it does not depend on the quadrature); the direct
    E4 pieces follow the stretching law as far as a tiny basis can; and the derivative M4 does not
    depend on the quadrature order beyond the stated step."""
    row = r6.compute_row(3, orders={"high": 6, "low": 4}, log=lambda *a: None)
    q = r6.row_quantities(row)
    assert row["N"] == 27 and set(row["cartesian"]) == {"-2", "-1", "0", "1", "2"}
    assert abs(q["norm_cartesian"]) < 1e-5 and abs(q["norm_cartesian"] - q["norm_laplacian"]) < 1e-10
    assert abs(q["Q27_cartesian"] / q["Q27_laplacian"] - 1) < 1e-9
    assert abs(q["P4_direct"] / q["P4_laplacian"] - 1) < 1e-9
    assert abs(q["hellmann_feynman"]) < 1e-9
    assert all(v < 0.1 for v in q["scaling_error"].values())      # measured: 0.036 to 0.050 in this tiny basis
    assert 10.2 < q["Q40"] < 10.8 and 0.14 < q["Q41"] < 0.17 and 16.8 < q["X"] < 17.0 and 0.03 < q["M4"] < 0.06
    assert q["M4_quadrature"] < 1e-3 and q["M4_differences"] < 1e-7
    # the direct E4 of the row is the Breit energy of this tiny basis: near -2.16
    assert abs(q["E4_direct"] + 2.16) < 0.05
