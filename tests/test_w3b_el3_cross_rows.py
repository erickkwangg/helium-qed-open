"""W3b item 1 (run 5): rows of E_L3's tensor and vector channels with the difference sources on exchange-symmetric
functions, and the study of the label-cross response at fixed photon energies (helium/w3/el3_cross_rows.py).
Exploratory (D-007). No published number is read. The builders' tests solve a small state and take about half a
minute, so the file is marked slow."""
import json
import pathlib
import sys

import numpy as np
import pytest

pytestmark = pytest.mark.slow

ROOT = pathlib.Path(__file__).resolve().parents[1]
W3 = ROOT / "helium" / "w3"
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    if str(ROOT / sub) not in sys.path:
        sys.path.insert(0, str(ROOT / sub))
import el3_cross_rows as cr  # noqa: E402
import el3_pl3  # noqa: E402
import el3_sym_sources as src  # noqa: E402

WHOLE = sorted((W3 / "el3_pl3_rows").glob("*.json"))
PLUS = sorted((W3 / "el3_cross_rows").glob("*_plus.json"))


@pytest.fixture(scope="module")
def small():
    import quadrature as qd
    from states import solve_state
    st = solve_state("2^3S", 4)
    pb, db = src.symmetric_bases(2, 2)
    return st, pb, db, qd.symmetric_rule(6)


def _same(A, B, n):
    return all(A[m][i, j] == B[m][i, j] for m in range(4) for i in range(n) for j in range(n))


def test_the_signed_d_matrices_are_w2s_for_both_signs(small):
    import de_states as de
    _, _, db, _ = small
    for sigma in (1, -1):
        assert _same(cr.components_d_signed(db, sigma, workers=2), de.build_components_de(db, sigma), len(db))
    assert _same(cr.components_d_signed(db, -1), el3_pl3.components_d(db), len(db))
    with pytest.raises(ValueError):
        cr.components_d_signed(db, 0)


def test_the_parallel_vectors_are_the_serial_bricks(small):
    st, pb, db, rule = small
    a = src.source_vectors_signed(st, pb, db, rule, 1, -1)
    b = cr.source_vectors_signed(st, pb, db, rule, 1, -1, workers=2)
    for k in "uvwdSt":
        assert np.max(np.abs(a[k] - b[k])) <= 1e-12 * np.max(np.abs(a[k])), k
    # with the triplet's signs the same code gives el3_pl3's own vectors
    c = cr.source_vectors_signed(st, pb, db, rule, -1, 1)
    d = el3_pl3.source_vectors(st, pb, db, rule)
    for k in "uvwdSt":
        assert np.max(np.abs(c[k] - d[k])) <= 1e-10 * np.max(np.abs(d[k])), k


def test_the_difference_gradient_by_quadrature_against_the_exact_vector(small):
    """Check 1 of a row, on a small basis: <Phi+|(d_1 - d_2) psi> by quadrature (order 6) against sym_p's exact one."""
    import sym_p
    st, pb, _, rule = small
    v = src.source_vectors_signed(st, pb, None, rule, 1, -1)["d"]
    bx = sym_p.gradient_vector_signed(pb, st.basis, st.x, -1)
    bx = np.array([float(bx[i, 0].mid()) for i in range(len(pb))])
    assert np.max(np.abs(v - bx)) <= 1e-4 * np.max(np.abs(bx))


def test_the_family_of_every_stored_whole_row_is_rebuilt_to_its_size():
    assert len(WHOLE) >= 39
    for path in WHOLE:
        row = json.loads(path.read_text())
        pb, db = cr.family_of(row)
        assert (len(pb) if pb else 0) == row["N_P"] and (len(db) if db else 0) == row["N_D"], path.name


def test_a_whole_rows_sums_by_channel_add_up_to_its_stored_closures_and_meet_the_state():
    row = json.loads((W3 / "el3_pl3_rows" / "S10_P5_D5.json").read_text())
    c = cr.channel_closures(row)
    for key in ("G3", "F3", "A3"):
        assert c[f"{key} E2"] + c[f"{key} E1E3"] == pytest.approx(row[f"closure_{key}"], rel=1e-12, abs=1e-13)
    tgt, lab = cr.label_targets(+1)                                  # direct + cross by channel: the whole's shares
    for key in ("G3", "F3", "A3"):
        assert tgt[f"{key} E2"] + tgt[f"{key} E1E3"] == pytest.approx(lab[key]["whole"], rel=1e-12)
    for k, v in c.items():
        assert v == pytest.approx(tgt[k], rel=2e-3), k


def test_the_limits_of_the_reading_are_the_docstrings():
    doc = cr.__doc__
    assert "READING, FIXED BEFORE ANY ROW OF THIS FILE EXISTS" in doc
    assert cr.LIMITS["G3"] == cr.LIMITS["F3"] == 1e-3 and cr.LIMITS["A3"] == 2e-3 and "within 1e-3" in doc and "within 2e-3" in doc
    assert (cr.LIMITS["pair G3"], cr.LIMITS["pair F3"], cr.LIMITS["pair A3"]) == (0.01, 0.03, 0.03)
    assert (cr.LIMITS["y low"], cr.LIMITS["y high"], cr.LIMITS["y at"]) == (0.6, 1.4, (100.0, 300.0)) and "between 0.6 and 1.4" in doc


def test_the_response_of_a_pair_is_half_the_difference_plus_the_magnetic_channel():
    """cross_response on made-up rows: one pseudostate per channel."""
    s = 0.5
    whole = {"s": s, "omegas_P": [2.0], "alpha_u": [1.0], "alpha_v": [0.5], "alpha_w": [0.0], "beta_d": [0.0],
             "omegas_D": [3.0], "sigma": [0.4], "tau": [0.0]}
    plus = {"s": s, "omegas_P": [4.0], "alpha_u": [0.2], "alpha_v": [0.5], "alpha_w": [0.0], "beta_d": [0.0],
            "omegas_D": [5.0], "sigma": [0.3], "tau": [0.0]}
    m1row = {"s": s, "omegas": [7.0], "mu": [0.6]}
    k = 10.0
    r = cr.cross_response(whole, plus, m1row, [k])
    e1 = 0.5 * (6 * 0.5 / (10 * s) * k / (2 + k) - 6 * 0.1 / (10 * s) * k / (4 + k))
    e2 = 0.5 * (-3 * 0.16 / (10 * s) * k / (3 + k) + 3 * 0.09 / (10 * s) * k / (5 + k))
    mm = k * 0.36 / (7 + k) / (2 * s)
    assert r["E1E3"][0] == pytest.approx(e1) and r["E2"][0] == pytest.approx(e2) and r["M1"][0] == pytest.approx(mm)
    assert r["cross"][0] == pytest.approx(e1 + e2 + mm)
    assert r["cross"][0] + r["direct"][0] == pytest.approx(r["whole"][0])


@pytest.mark.skipif(not PLUS, reason="no matched row stored yet")
def test_every_stored_matched_row_passes_its_built_in_checks():
    for path in PLUS:
        row = json.loads(path.read_text())
        whole = json.loads((W3 / "el3_pl3_rows" / f"{row['partner_of']}.json").read_text())
        assert (row["exchange_sign"], row["source_sign"]) == (1, -1)
        for k in ("omega_s", "N_P", "N_D", "order", "ladder", "points"):
            assert row[k] == whole[k], (path.name, k)
        g = cr.guards(row)
        assert g["check1"] <= cr.LIMITS["check1"] and g["check2"] <= cr.LIMITS["check2"] and g["check3"] <= cr.LIMITS["check3"], path.name
        # no pole: the lowest symmetric levels lie above 2^3S
        assert row["N_P"] + row["N_D"] > 0
        if row["N_P"]:
            assert min(row["omegas_P"]) > 0.05, path.name
        if row["N_D"]:
            assert min(row["omegas_D"]) > 0.1, path.name
        # the stored closures are the stored vectors' sums
        c = cr.channel_closures(row)
        for k, v in row["closures"].items():
            assert c[k] == pytest.approx(v, rel=1e-12), (path.name, k)
