"""Slow tests for task R3 (W2). Run 5: one row of the E'_A table recomputed from scratch
(helium/w2/ea_prime.py; a three-dimensional quadrature over about a million points). Run 6: the
stored terms of spin_second_order.py derived again, and one row of the E_B and E_C table recomputed.
Run 8: the E'_A row again with its right-hand side in long double. Run 9: one coarse row with
three terms taken out, whole and in two blocks of points."""
import json
import pathlib
import sys

import pytest

pytestmark = pytest.mark.slow

ROOT = pathlib.Path(__file__).resolve().parents[1]
W2 = ROOT / "helium" / "w2"
sys.path.insert(0, str(W2))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))


def test_ea_prime_row_recomputed():
    """Omega = 4, order 6, log_rule: the committed row is reproduced; the plain sum from the same
    vector b equals the row of the plain-only code path with H5's rule to the quadrature's accuracy
    (the two rules differ only by extra panels at the nuclei)."""
    import ea_prime as ea

    stored = json.loads((W2 / "ea_prime_23S.json").read_text())
    row = [r for r in stored["rows"] if (r["omega"], r["quadrature_n"], r["rule"], r.get("arithmetic", "double"))
           == (4, 6, "log", "double")][0]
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


def test_ea_prime_row_in_long_double():
    """Run 8: the same row (Omega = 4, order 6, log_rule) with the basis functions and their sums in
    long double. In this small basis rounding does no harm, so the two arithmetics must agree: to
    1e-10 in the second-order part and in the plain sum."""
    import ea_prime as ea

    stored = json.loads((W2 / "ea_prime_23S.json").read_text())
    row = [r for r in stored["rows"] if (r["omega"], r["quadrature_n"], r["rule"], r.get("arithmetic", "double"))
           == (4, 6, "log", "double")][0]
    new = ea.ea_prime_regularized(4, n=6, prec=512, rule="log", log=lambda *a: None, arithmetic="longdouble")
    assert new["arithmetic"] == "longdouble" and new["N"] == 48
    for key in ("EA_prime_plain", "EA_prime_transformed", "smooth_second_order", "Q_f", "Q_g", "H_A_prime"):
        assert float(new[key]) == pytest.approx(float(row[key]), abs=1e-10), key


def test_spin_second_order_terms_derived_again():
    """spin_second_order_terms.json holds what derive_scalar_terms gives (about two minutes of SymPy)."""
    import sympy as sp

    import spin_second_order as sso

    for name in ("B", "C"):
        fresh, stored = sso.derive_scalar_terms(name), sso.scalar_terms(name)
        for key in ("F", "u", "g0"):
            a = {t[1:]: t[0] for t in fresh[key]}
            b = {t[1:]: t[0] for t in stored[key]}
            assert set(a) == set(b), (name, key)
            assert all(sp.expand(a[k] - b[k]) == 0 for k in a), (name, key)


def test_spin_second_order_row_recomputed():
    """Omega_S = 6, Omega_P = 4, order 6, log_rule: the committed rows of E_B and E_C are reproduced."""
    import spin_second_order as sso
    import spin_second_order_23S as tab
    from states import solve_state

    state = solve_state("2^3S", 6)
    new = sso.second_order(state, 4, n=6, rule="log", log=lambda *a: None)
    data = tab.load()
    for name in ("B", "C"):
        row = [r for r in data["rows"][name] if tab._key(r) == (6, 4, 6, "log")][0]
        assert new[name]["N_P"] == row["N_P"]
        for key in ("plain", "transformed", "smooth_second_order", "X_f", "X_g"):
            assert float(new[name][key]) == pytest.approx(float(row[key]), abs=2e-10), (name, key)


def test_ea_prime_third_row_recomputed_whole_and_in_blocks(tmp_path):
    """Run 9 (NOTES.md 15): Omega = 4, order 4, three terms taken out. The by-product without U3 is
    run 8's two-term row of the same basis and order; the same row from two blocks of points has the
    same digits; the expectation values alone (no basis functions) equal those of the full row; and
    the integration by parts <psi|U3> = (Z/4)<1/r1 + 1/r2> closes to the order-4 quadrature error."""
    import ea_prime as ea

    quiet = lambda *a: None
    row = ea.ea_prime_third(4, n=4, log=quiet)
    two = ea.ea_prime_regularized(4, n=4, rule="log", arithmetic="longdouble", mu=ea.MU_EE, log=quiet)
    assert row["EA_prime_two_terms"] == two["EA_prime_transformed"]
    assert float(row["smooth_second_order_two_terms"]) == pytest.approx(float(two["smooth_second_order"]), abs=1e-13)
    assert float(row["EA_prime_plain"]) == pytest.approx(float(two["EA_prime_plain"]), abs=1e-12)
    # the third term halves the second-order part at this basis (the rest of the sum moved into expectation values)
    assert -0.045 < float(row["smooth_second_order"]) < -0.030
    assert float(row["smooth_second_order_two_terms"]) < -0.060
    paths = [str(tmp_path / f"block{k}.npz") for k in (0, 1)]
    for k, path in enumerate(paths):
        ea.third_vectors_part(4, 4, (k, 2), path)
    blocks = ea.ea_prime_third(4, n=4, log=quiet, parts=paths)
    for key in ("EA_prime_transformed", "smooth_second_order", "expectation_part", "X_f3", "X_g3", "EA_prime_two_terms"):
        assert float(blocks[key]) == pytest.approx(float(row[key]), abs=1e-11), key
    assert blocks["blocks"] == 2
    psi_only = ea.ea_prime_third(4, n=4, log=quiet, psi_only=True)
    assert "EA_prime_transformed" not in psi_only
    for key in ("X_f3", "X_g3", "Q_g"):
        assert float(psi_only[key]) == pytest.approx(float(row[key]), abs=1e-11), key
    # Q_f uses <H'_A> = x.b/s in the full row and the same integral over psi alone here
    assert float(psi_only["Q_f"]) == pytest.approx(float(row["Q_f"]), abs=1e-9)
    c = row["checks_third"]
    assert abs(c["U3_mean_minus_virial"]) < 1e-3 and abs(c["U3_mean_minus_h5"]) < 1e-13
    assert abs(c["H_A_prime_pointwise"] - c["H_A_prime_by_parts"]) < 1e-5
    assert float(row["H_A_prime"]) == pytest.approx(c["H_A_prime_by_parts"], abs=1e-10)
