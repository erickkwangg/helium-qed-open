"""W3 run 16: the symmetric source of P_L3 of 2^3P on its three families of intermediate states
(helium/w3/el3_p_sym.py). Diagnostics only: no response, no value of E_L3, no published number."""
import json
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import el3_p_sym as es  # noqa: E402
import odd_states as od  # noqa: E402

ROWS = ROOT / "helium" / "w3" / "el3_p_sym_rows"


def _random_x(n=7, seed=3):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(n, 3, 3, 3))
    X = (X + X.transpose(0, 2, 1, 3)) / 2
    return X - np.einsum("ij,nk->nijk", np.eye(3), np.einsum("nllk->nk", X)) / 3


def test_the_three_parts_rebuild_the_tensor_and_carry_the_factors_20_3_6_1():
    """Numerically, on random tensors that are symmetric and traceless in (i, j): identity `30` (checked in
    SymPy in el3_p_identity.py) and the norms with the factors of rank3_norms."""
    X = _random_x()
    T1, T2, T3 = es.parts(X)
    assert np.max(np.abs(es.rebuild(T1, T2, T3) - X)) < 1e-14
    n0 = np.einsum("nijk,nijk->n", X, X)
    n1, n2, n3 = (np.einsum("nc,nc->n", t.reshape(7, -1), t.reshape(7, -1)) for t in (T1, T2, T3))
    assert np.max(np.abs(n0 - es.FACTOR["Po"] * n1 - es.FACTOR["Do"] * n2 - es.FACTOR["Fo"] * n3)) < 1e-13
    assert min(n1.min(), n2.min(), n3.min()) > 1e-3
    # T2 is symmetric and traceless; T3 is symmetric in every pair and traceless
    assert np.max(np.abs(T2 - T2.transpose(0, 2, 1))) < 1e-15 and np.max(np.abs(np.einsum("nii->n", T2))) < 1e-15
    assert np.max(np.abs(T3 - T3.transpose(0, 2, 1, 3))) < 1e-15
    assert np.max(np.abs(T3 - T3.transpose(0, 1, 3, 2))) < 1e-15
    assert np.max(np.abs(np.einsum("nllk->nk", T3))) < 1e-15


def test_the_parts_are_orthogonal_to_the_other_families_tensors():
    """A 3F^o basis tensor contracted with X sees only T^ijk; a wrong split would show here."""
    X = _random_x(4, seed=5)
    T1, T2, T3 = es.parts(X)
    rng = np.random.default_rng(8)
    x1, x2 = rng.normal(size=(4, 3)), rng.normal(size=(4, 3))
    for kind in ("111", "112", "122", "222"):
        t = es.tensor_at(kind, x1, x2)
        assert t.shape == (4, 27)
        assert np.max(np.abs(np.einsum("nc,nc->n", t, X.reshape(4, 27))
                             - np.einsum("nc,nc->n", t, T3.reshape(4, 27)))) < 1e-12
    for kind in ("n1", "n2"):
        assert es.tensor_at(kind, x1, x2).shape == (4, 9)


def _rows():
    return {p.name: json.loads(p.read_text()) for p in sorted(ROWS.glob("*.json"))}


def _plain(rows):
    """The rows with all six families, no steep rungs, the state at Omega = 4 and order 8, by family Omega."""
    return [r for _, r in sorted((r["omega"], r) for r in rows.values()
                                 if r["omega_state"] == 4 and r["order"] == 8 and not r.get("rungs")
                                 and "closure_total" in r)]


def test_stored_closure_rows():
    """Odd families: each closure of <t|t> lies below the directly integrated norm of its part and holds most
    of it, and grows with the basis. Even families: the closure of <w|d> is near its part. The parts add up to
    the totals. The moments formed here are those of el3_p_a3.py's stored smoke row (the same state and order)."""
    rows = _rows()
    assert len(rows) >= 3
    odd, even = tuple(es.FACTOR), es.EVEN
    for name, row in rows.items():
        assert abs(row["norm_check"]) < 1e-5, name
        assert row["split_error"] < 1e-12, name
        assert abs(row["L2"] - 2) < 1e-10, name
        if "closure_total" in row:                       # a row with all six families
            for key, fams in [(k, odd) for k in es.SYMMETRIC_PAIRS] + [(k, even) for k in es.VECTOR_PAIRS]:
                total = sum(row["families"][f]["direct"][key] for f in fams)
                assert abs(total - row["total"][key]) < 1e-10 * abs(row["total"][key]), (name, key)
            assert abs(row["closure_total"]["tt"] / row["total"]["tt"] - 1) < 0.01, name
            assert abs(row["closure_total"]["wd"] / row["total"]["wd"] - 1) < 0.005, name
        for fam in odd:
            if fam not in row["families"]:
                continue
            d, c = row["families"][fam]["direct"], row["families"][fam]["closure"]
            assert 0.9 * d["tt"] < c["tt"] < d["tt"] * (1 + 1e-6), (name, fam)
            assert 0 < c["SS"] < d["SS"], (name, fam)
        for fam in even:
            if fam not in row["families"]:
                continue
            d, c = row["families"][fam]["direct"], row["families"][fam]["closure"]
            assert abs(c["wd"] - d["wd"]) < 0.05 * abs(d["wd"]), (name, fam)
    same = _plain(rows)
    assert len(same) >= 2
    for small, large in zip(same, same[1:]):
        for fam in odd:
            for key in ("tt", "SS"):
                assert large["families"][fam]["closure"][key] > small["families"][fam]["closure"][key], (fam, key)
        for const in ("G3", "F3", "A3"):
            gap = lambda r: abs(r["constants_closure"][const] - r["constants_direct"][const])     # noqa: E731
            assert gap(large) < gap(small), const
    # the direct moments against el3_p_a3.py's smoke row (Omega = 4, order 8): F_3 minus rule F3's value
    import el3_p_a3
    f3_rule = json.loads((ROOT / "helium" / "w3" / "el3_f3.json").read_text())["2^3P"]["F3"]["value"]
    for row in same:
        assert abs(row["constants_direct"]["F3"] - float(f3_rule) - el3_p_a3.SMOKE["F3"]) < 1e-9


def test_energy_weighted_sums_use_the_new_hamiltonians_consistently():
    """Within a basis, tHt = <t|(H - E)|t> from the family's exact kinetic, nuclear and repulsion matrices.
    H - E is positive on the 3D^o and 3F^o families (and on 3P^o up to the state's own variational error), so
    with a = the mixed closure of <t|S>, b = tHt and c = the direct <t|S>: a^2 <= b c (Cauchy-Schwarz), and
    b rises toward c with the basis. For the vector sources wHd tends to the direct <w|v>."""
    rows = _rows()
    for name, row in rows.items():
        for fam in es.FACTOR:
            if fam not in row["families"]:
                continue
            d, c = row["families"][fam]["direct"], row["families"][fam]["closure"]
            # no ordering of b against a or c is required (the projector is orthogonal in the overlap, not in
            # H - E; with steep rungs b comes out slightly above c); Cauchy-Schwarz is
            assert c["tHt"] > 0 and c["tS"] > 0, (name, fam)
            assert c["tS"] ** 2 <= c["tHt"] * d["tS"] * (1 + 1e-9), (name, fam)
        for fam in es.EVEN:
            if fam not in row["families"]:
                continue
            d, c = row["families"][fam]["direct"], row["families"][fam]["closure"]
            assert abs(c["wHd"] - d["wv"]) < 0.6 * abs(d["wv"]), (name, fam)
    same = _plain(rows)
    for small, large in zip(same, same[1:]):
        for fam in es.FACTOR:
            assert large["families"][fam]["closure"]["tHt"] > small["families"][fam]["closure"]["tHt"], fam
        for fam in es.EVEN:
            gap = lambda r: abs(r["families"][fam]["closure"]["wHd"] - r["families"][fam]["direct"]["wv"])   # noqa: E731
            assert gap(large) < gap(small), fam


def test_moments_of_the_larger_state_are_rule_a3p_rows():
    """The row with the state at Omega = 6 (order 8) against the stored row of rule A3P at Omega = 6 (order 12,
    el3_a3_23P.json): the same G_3, F_3, A_3 and <w|v> up to the quadrature order. Our own numbers on both sides."""
    row = _rows()["S6_O3_n8.json"]
    ref = [r for r in json.loads((ROOT / "helium" / "w3" / "el3_a3_23P.json").read_text())["rows"]
           if r["omega"] == 6 and r["order"] == 12][0]
    assert abs(row["constants_direct"]["G3"] - ref["G3"]) < 1e-7
    assert abs(row["constants_direct"]["F3"] - ref["F3"]) < 1e-7
    assert abs(row["constants_direct"]["A3"] - ref["A3"]) < 2e-5
    assert abs(row["total"]["wv"] - ref["w_v"]) < 1e-6 and abs(row["total"]["ud"] - ref["u_d"]) < 1e-6
    # the closures do not depend on the state beyond its own error: the same family bases at state Omega = 4
    small = _rows()["S4_O3_n8.json"]
    for fam in es.FACTOR:
        assert abs(row["families"][fam]["closure"]["tt"] - small["families"][fam]["closure"]["tt"]) < 1e-4


@pytest.mark.slow
def test_exact_overlap_matrices_against_quadrature():
    """The full contraction of the overlap by quadrature equals 2 pi^2 c times the stored exact matrix, c = 3
    (3P^o, pstate.py's one component), 1 (3D^o), 1 (3F^o): the exchange signs and the contraction convention."""
    cases = {"Po": [("1", f) for f in es.pstate_set(1, "3/5", "2")],
             "Do": od.odd_set(1, "3/5", "2", "n1") + od.odd_set(1, "2", "3/5", "n1"),
             "Fo": od.odd_set(1, "3/5", "2", "111") + od.odd_set(1, "2", "3/5", "112")}
    for family, basis in cases.items():
        assert es.gram_check(family, basis, order=6) < 1e-4, family


@pytest.mark.slow
def test_a_small_closure_row_end_to_end():
    row = es.closure_row(4, 1, order=6)
    for fam in es.FACTOR:
        d, c = row["families"][fam]["direct"], row["families"][fam]["closure"]
        assert 0.6 * d["tt"] < c["tt"] < d["tt"], fam
    assert abs(sum(row["families"][f]["direct"]["tt"] for f in es.FACTOR) - row["total"]["tt"]) < 1e-10
    assert abs(row["norm_check"]) < 1e-5


def test_steep_rungs_complete_the_new_families_and_not_yet_the_p_odd_family():
    """The first-look row with rungs 5 to 160 (a + b + c <= 1 on each): the closures of the commutator source
    S reach 98 per cent of their parts in the 3D^o and 3F^o families and 85 per cent in 3P^o, whose rungs
    lack the d wave on the steep electron (NOTES.md 24e). Stored facts of a diagnostic row."""
    row = _rows()["S4_O3_n8_rungs.json"]
    frac = {fam: row["families"][fam]["closure"]["SS"] / row["families"][fam]["direct"]["SS"] for fam in es.FACTOR}
    assert frac["Do"] > 0.98 and frac["Fo"] > 0.98 and 0.80 < frac["Po"] < 0.90
    for fam in ("Do", "Fo"):
        f = row["families"][fam]
        assert 0.9999 < f["closure"]["tt"] / f["direct"]["tt"] < 1
        assert abs(f["closure"]["tS"] / f["direct"]["tS"] - 1) < 1e-3
    for fam, low in (("Se", 0.8), ("Pe", 0.97), ("De", 0.97)):
        f = row["families"][fam]
        assert low < f["closure"]["uv"] / f["direct"]["uv"] < 1, fam
    assert abs(row["closure_total"]["wd"] / row["total"]["wd"] - 1) < 1e-5


def test_the_reference_state_carries_no_weight_in_the_p_odd_part():
    """Stored output of `el3_p_sym.py refweight`: the 2^3P state itself, the pseudostate at omega = 0 of the
    3P^o family, has a vanishing weight in t and in S, falling with the state's own error."""
    rows = json.loads((ROOT / "helium" / "w3" / "el3_p_sym_refweight.json").read_text())
    by = {r["omega_state"]: r for r in rows}
    for r in rows:
        assert r["weight_t"] < 1e-12 * r["part_tt"]
        assert r["weight_S"] < 1e-8 * r["part_SS"]
        assert abs(r["part_tt"] - 0.70903) < 2e-5
    assert by[6]["weight_S"] < by[4]["weight_S"]
    # the same part of <t|t> as in the closure rows
    row = _rows()["S4_O4_n8.json"]
    assert abs(by[4]["part_tt"] - row["families"]["Po"]["direct"]["tt"]) < 1e-9


def test_the_d_wave_vector_on_the_rungs_completes_the_p_odd_family():
    """Addendum of run 16, stored facts of diagnostic rows: with odd_states.py's vector 'q1' on each rung the
    3P^o closure of <S|S> reaches the level of the other two families with fewer functions than rungs with
    a + b + c <= 2 need (204 against 300)."""
    rows = _rows()
    frac = {}
    for key, name in (("r1", "S4_O3_n8_rungs.json"), ("r2", "S4_O3_n8_rungs_Po_r2.json"),
                      ("d0", "S4_O3_n8_rungs_Po_r1_d0.json"), ("d1", "S4_O3_n8_rungs_Po_r1_d1.json")):
        f = rows[name]["families"]["Po"]
        frac[key] = (f["N"], f["closure"]["SS"] / f["direct"]["SS"], f["closure"]["tt"] / f["direct"]["tt"])
    assert [frac[k][0] for k in ("r1", "d0", "d1", "r2")] == [156, 168, 204, 300]
    assert frac["r1"][1] < 0.86 < 0.975 < frac["d0"][1] < frac["r2"][1] < frac["d1"][1] < 1
    assert frac["d1"][2] > 0.9999 and frac["d0"][2] > 0.9995


def test_contraction_of_a_p_odd_basis_with_the_d_wave_vector():
    plain = es.family_basis("Po", 1)
    mixed = es.family_basis("Po", 1, rungs=("5",), rung_omega=0, po_d_omega=0)
    assert es.contraction_of("Po", plain) == 3 and es.contraction_of("Po", mixed) == 1
    assert {k for k, _ in mixed} == {"1", "q1"} and len(mixed) == len(plain) + 4 + 2
    assert es.contraction_of("Fo", es.family_basis("Fo", 1)) == 1


def test_six_families_with_rungs_give_the_constants_of_the_moments():
    """Second addendum of run 16, stored facts of one diagnostic row: all six families with rungs 5 to 160 and
    the d-wave vector on the 3P^o rungs. The closure forms of G_3, F_3, A_3 against the moments on the same
    state; the 3S^e family is then the least complete."""
    row = _rows()["S4_O3_n8_rungs_d1.json"]
    assert row["po_d_omega"] == 1 and sum(f["N"] for f in row["families"].values()) == 1059
    d, c = row["constants_direct"], row["constants_closure"]
    assert abs(c["G3"] - d["G3"]) < 5e-5
    assert abs(c["F3"] - d["F3"]) < 3e-3
    assert 0.98 < c["A3"] / d["A3"] < 1
    for fam in es.FACTOR:
        f = row["families"][fam]
        assert 0.985 < f["closure"]["SS"] / f["direct"]["SS"] < 1, fam
    held = {fam: row["families"][fam]["closure"]["uv"] / row["families"][fam]["direct"]["uv"] for fam in es.EVEN}
    assert min(held, key=held.get) == "Se" and 0.75 < held["Se"] < 0.85 < 0.97 < min(held["Pe"], held["De"])
    # the 3P^o part of this row is the row of the family alone
    alone = _rows()["S4_O3_n8_rungs_Po_r1_d1.json"]["families"]["Po"]["closure"]
    assert abs(alone["SS"] - row["families"]["Po"]["closure"]["SS"]) < 1e-9
