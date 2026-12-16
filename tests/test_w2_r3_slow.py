"""Slow tests for task R3 (W2). Run 5: one row of the E'_A table recomputed from scratch
(helium/w2/ea_prime.py; a three-dimensional quadrature over about a million points). Run 6: the
stored terms of spin_second_order.py derived again, and one row of the E_B and E_C table recomputed.
Run 8: the E'_A row again with its right-hand side in long double."""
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
