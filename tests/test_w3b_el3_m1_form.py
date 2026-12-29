"""W3b item 1 (run 4): the magnetic-dipole channel of E_L3's label pieces (helium/w3/el3_m1_form.py).
Exploratory (D-007). The SymPy parts take about half a minute, so the file is marked slow."""
import json
import math
import pathlib
import sys

import numpy as np
import pytest
import sympy as sp

pytestmark = pytest.mark.slow

ROOT = pathlib.Path(__file__).resolve().parents[1]
W3 = ROOT / "helium" / "w3"
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    if str(ROOT / sub) not in sys.path:
        sys.path.insert(0, str(ROOT / sub))
import el3_m1_form as m1  # noqa: E402


def test_the_average_over_directions_gives_three_channels_and_no_trace_term():
    checks = m1.multipole_split()
    assert len(checks) == 4 and all(checks.values()), checks


def test_the_k2_constant_has_no_same_electron_part_only_with_the_channel():
    checks = m1.closure_identities()
    assert len(checks) == 4 and all(checks.values()), checks


def test_the_same_electron_part_of_the_k_constant_is_the_kinetic_energy():
    checks = m1.phase_identity()
    assert len(checks) == 2 and all(checks.values()), checks


def test_the_source_is_the_commutator_and_the_two_labels_are_opposite():
    checks = m1.commutator()
    assert len(checks) == 5 and all(checks.values()), checks


def test_the_lead_form_where_the_electrons_meet():
    checks = m1.lead_form()
    assert len(checks) == 4 and all(checks.values()), checks


def test_the_channel_cancels_run_3_term_for_any_a_and_b():
    c = m1.coefficients()
    alpha, beta, same = c["c(m, m)"]
    assert same and sp.simplify(alpha - 44 * sp.pi / 15) == 0 and sp.simplify(beta + 4 * sp.pi / 5) == 0
    ea, eb, esame = c["B_ee density (run 3)"]
    assert esame and sp.simplify(ea - 22 * sp.pi / 15) == 0 and sp.simplify(eb + 2 * sp.pi / 5) == 0
    assert c["B_M1 density + B_ee density = 0, every monomial"] is True
    assert c["S state: B_M1 / Q_6T(b^2)"] == -sp.Rational(4, 15)


def test_the_angular_integral_by_numerical_quadrature():
    """c(m, m)'s angular integral on a product grid, for one a and b, against the SymPy form (the factor in front of
    the angular integral is 1: (1/(2 pi)^3) (pi/2) (4 pi)^2 = 1/pi ... times pi from the grid's own measure)."""
    a = np.array([0.3, -1.1, 0.7])
    b = np.array([1.3, 0.2, -0.5])
    x, wx = np.polynomial.legendre.leggauss(40)
    ph = (np.arange(80) + 0.5) * 2 * math.pi / 80
    tot = 0.0
    for ct, w in zip(x, wx):
        stn = math.sqrt(1 - ct * ct)
        q = np.stack([stn * np.cos(ph), stn * np.sin(ph), np.full(ph.size, ct)], axis=1)
        f = 4 * math.pi * (a[None, :] - 2 * q * (q @ a)[:, None])
        fm = np.cross(np.broadcast_to(b, f.shape), f)
        tot += w * np.sum(np.einsum("ni,ni->n", fm, fm)) * (2 * math.pi / 80)
    c_num = tot / (2 * math.pi)**3 * (math.pi / 2)
    c_sym = 44 * math.pi / 15 * (a @ a) * (b @ b) - 4 * math.pi / 5 * (a @ b)**2
    assert abs(c_num / c_sym - 1) < 1e-12


def test_the_stored_derivation():
    text = (W3 / "el3_m1_form.txt").read_text()
    assert "all checks pass: True" in text and "FAIL" not in text
    rec = json.loads((W3 / "el3_m1_form.json").read_text())
    assert rec["cancel"] is True and rec["all checks pass"] is True
    assert rec["c(m, m)"] == {"alpha": "44*pi/15", "beta": "-4*pi/5"}
    assert rec["S state: B_M1 / Q_6T(b^2)"] == "-4/15"


def test_the_docstring_states_the_reading_before_the_rows():
    doc = m1.__doc__
    for phrase in ("READING, fixed before the rows", "in support", "against", "not resolved", "within 30 %", "to 10 %"):
        assert phrase in doc


def test_verdict():
    lim = -0.007
    assert m1.verdict([-0.0075, -0.0080], [-0.0076, -0.0081], lim) == "in support"
    assert m1.verdict([-0.0075, -0.0080], [-0.0095, -0.0081], lim) == "not resolved"       # the rows disagree
    assert m1.verdict([-0.0150, -0.0160], [-0.0151, -0.0161], lim) == "against"
    assert m1.verdict([+0.0070, +0.0072], [+0.0070, +0.0072], lim) == "against"            # the wrong sign
    assert m1.verdict([-0.0075, -0.0100], [-0.0075, -0.0100], lim) == "not resolved"       # near at one k only


@pytest.fixture(scope="module")
def small_state():
    from states import solve_state
    return solve_state("2^3S", 4)


def test_two_routes_to_the_fields(small_state):
    """l_1 from the Cartesian gradient against -n psi_r/r, m_1 from the potential's gradient against -n psi/r^3,
    and l_1 + l_2 = 0, at random triangles."""
    from hessian import Evaluator2
    rng = np.random.default_rng(5)
    r1, r2 = rng.uniform(0.2, 3.0, 400), rng.uniform(0.2, 3.0, 400)
    r = np.abs(r1 - r2) + rng.uniform(0.05, 0.95, 400) * (r1 + r2 - np.abs(r1 - r2))
    ev = Evaluator2(small_state.float_coefficients())
    psi, nn, L, M, diffs = m1.point_fields(ev, r1, r2, r)
    assert max(diffs) < 1e-6
    assert np.all(nn > 0) and np.max(np.abs(M + psi / r**3)) == 0.0


def test_the_matrices_are_pe_states_with_sigma_minus_one():
    import pe_states as pe
    prims = pe.pe_set(2, "5/2", "4/5", -1) + pe.pe_set(3, "4", "4", -1)
    ref = pe.build_components_pe(prims, -1)
    for workers in (1, 2):
        got = m1.components_pe_signed(prims, -1, workers)
        for A, B in zip(got, ref):
            assert all(A[i, j] == B[i, j] for i in range(len(prims)) for j in range(len(prims)))
    plus = m1.components_pe_signed(prims, 1, 1)
    assert any(plus[0][i, j] != ref[0][i, j] for i in range(len(prims)) for j in range(len(prims)))


def test_a_small_row_obeys_its_sum_rules(small_state):
    """A row on 27 functions: the quadrature's overlap against the exact one, the spectrum against a linear solve,
    and the three sums against the state alone (from below for the closure, which converges slowly)."""
    row = m1.build_row(4, 3, order=8, workers=1)
    # order 8: the quadrature's overlap is 1.9e-8 from the exact one (measured; my first limit, 1e-8, was a guess)
    assert row["N"] == len(m1.m1_basis(3)) and row["check1_overlap_quadrature_relative"] < 1e-6
    assert max(abs(v) for v in row["check2_spectrum_minus_solve_relative"]) < 1e-8
    tgt = m1.state_row(small_state, 8)
    assert abs(row["sum_ll"] / tgt["ll"] - 1) < 0.05
    assert abs(row["sum_lm"] / tgt["lm"] - 1) < 0.10
    assert 0.5 < row["sum_mm"] / tgt["mm"] < 1.0 + 1e-9
    assert min(row["omegas"]) > 0.3                                     # doubly excited states only: no pole
    kp = m1.kpt_m1(row, [1.0, 10.0, 100.0])
    assert np.all(np.diff(kp) > 0) and kp[-1] < row["sum_mm"] / 2       # rises to its closure from below


# ---- stored outputs of run 4 (estimates; the pins are this run's numbers, not published ones) -------------------
def test_the_stored_constants_of_the_channel():
    rec = json.loads((W3 / "el3_m1_number.json").read_text())
    assert [(r["omega"], r["order"]) for r in rec["rows"]] == [(8, 10), (10, 10), (10, 12)]
    assert all(abs(r["norm_rel"]) < 1e-8 for r in rec["rows"])
    assert all(max(r["route differences (l_1, m_1, l_1 + l_2), relative"]) < 1e-4 for r in rec["rows"])
    assert abs(rec["G3_cross_M1"] - 0.0004013277) < 2e-10 and rec["u"]["G3_cross_M1"] < 1e-8
    assert abs(rec["F3_cross_M1"] + 0.0011113194) < 2e-10 and rec["u"]["F3_cross_M1"] < 1e-8
    assert abs(rec["A_M1"] - 0.0051804040) < 2e-10 and rec["u"]["A_M1"] < 1e-7
    last = rec["rows"][-1]
    assert last["ll"] > 0 and last["lm"] > 0 and last["mm"] > 0            # <l|X|l> > 0: no state below 2^3S here


def _rows():
    return {p.stem: json.loads(p.read_text()) for p in sorted((W3 / "el3_m1_rows").glob("S10_O*.json"))}


def test_the_stored_rows_pass_their_checks():
    rows = _rows()
    assert {"S10_O6", "S10_O8", "S10_O10"} <= set(rows)
    tgt = json.loads((W3 / "el3_m1_number.json").read_text())["rows"][-1]
    prev = None
    for name in sorted(rows, key=lambda n: rows[n]["N"]):
        r = rows[name]
        assert r["check1_overlap_quadrature_relative"] < 1e-8
        assert max(abs(v) for v in r["check2_spectrum_minus_solve_relative"]) < 1e-10
        ll, lm, mm = r["sum_ll"] / tgt["ll"] - 1, r["sum_lm"] / tgt["lm"] - 1, r["sum_mm"] / tgt["mm"] - 1
        if name == "S10_O12":
            # the row added after the reading: its first sum OVERSHOOTS by 1.4e-6, which a sum over a subspace cannot
            # do with exact vectors (quadrature noise on a nearly dependent basis); it is a flagged reading only
            assert 0 < ll < 5e-6 and -3e-3 < lm < 0 and -0.10 < mm < 0
            prev = (prev[0], lm - 1e-9, mm - 1e-9) if prev is not None else None
            continue
        assert -2e-4 < ll < 0 and -3e-3 < lm < 0 and -0.10 < mm < 0      # each sum approaches its target from below
        assert all(abs(v - 1) < 1e-4 for v in r["check4_mu_over_omega_lambda"][:4])
        assert 1.59 < min(r["omegas"]) < 1.61                             # the lowest 1P^e level: no pole
        if prev is not None:
            assert ll > prev[0] and lm > prev[1] and mm > prev[2]       # and improves with the basis
        prev = (ll, lm, mm)
    assert rows["S10_O10"]["N"] == 411 and rows["S10_O8"]["N"] == 235 and rows["S10_O6"]["N"] == 118


def test_the_reading_fixed_before_the_rows():
    """Recomputed from the stored rows on S10_O8 and S10_O10 (the two largest rows when the reading was applied)."""
    rows = _rows()
    a_m1 = json.loads((W3 / "el3_m1_number.json").read_text())["A_M1"]
    bee = json.loads((W3 / "el3_tail_number.json").read_text())["B_ee"]
    y = {n: np.sqrt(np.array([10.0, 30.0])) * (m1.kpt_m1(rows[n], [10.0, 30.0]) - a_m1) for n in ("S10_O8", "S10_O10")}
    assert m1.verdict(list(y["S10_O10"]), list(y["S10_O8"]), -bee) == "in support"
    assert abs(y["S10_O10"][0] / -bee - 1.039) < 2e-3 and abs(y["S10_O10"][1] / -bee - 1.116) < 2e-3
    rec = json.loads((W3 / "el3_m1_read.json").read_text())
    assert rec["verdict"] == "in support" and abs(rec["B_M1 predicted"] + bee) < 1e-15
    text = (W3 / "el3_m1_read.txt").read_text()
    assert "in support" in text and "S10_O10" in text


def test_the_first_push_holds_the_reading_and_no_row():
    """The derivation, the row tool and the reading's text were pushed (43ff517) before any row or constant existed."""
    import subprocess
    try:
        out = subprocess.run(["git", "show", "--stat", "--format=%H", "43ff517"], cwd=ROOT, capture_output=True, text=True, check=True).stdout
    except (subprocess.CalledProcessError, FileNotFoundError):
        pytest.skip("no git history here")
    assert "el3_m1_form.py" in out and "el3_m1_rows" not in out and "el3_m1_number" not in out
    doc = subprocess.run(["git", "show", "43ff517:helium/w3/el3_m1_form.py"], cwd=ROOT, capture_output=True, text=True, check=True).stdout
    assert "READING, fixed before the rows" in doc and "within 30 %" in doc


def test_the_label_split_on_a_small_state(small_state):
    """cross + direct is the whole on the same points; G_3 has no same-electron part; F_3's is the kinetic energy;
    the magnetic-dipole shares are those of `state_row`."""
    r = m1.label_row(small_state, 6)
    for key in ("G3", "F3", "A3"):
        assert abs(r[key]["cross + direct - whole"]) < 1e-11
    assert abs(r["G3"]["direct"]) < 1e-15 and r["G3"]["cross"] > 0.03
    assert abs(r["F3"]["direct"] - float(small_state.exact["T"].mid())) < 1e-4
    s = m1.state_row(small_state, 6)
    assert abs(r["G3"]["cross M1"] - s["ll"] / 2) < 1e-14
    assert abs(r["F3"]["cross M1"] + s["lm"] / 2) < 1e-14
    assert abs(r["A3"]["cross M1"] - s["mm"] / 2) < 1e-14


def test_the_stored_label_split():
    rec = json.loads((W3 / "el3_m1_labels.json").read_text())
    rows = rec["rows"]
    assert [(r["omega"], r["order"]) for r in rows] == [(8, 10), (10, 10), (10, 12)]
    stored = {(r["omega"], r["order"]): r for r in json.loads((W3 / "el3_a3_23S.json").read_text())["rows"]}
    for r in rows:
        for key in ("G3", "F3", "A3"):
            assert abs(r[key]["cross + direct - whole"]) < 1e-12
            ref = stored.get((r["omega"], r["order"]))
            if ref is not None:
                assert abs(r[key]["whole"] - ref[key]) < 1e-11            # rule A3's own rows, the same points
        assert abs(r["G3"]["direct"]) < 1e-15                             # no same-electron part at any point
    num = json.loads((W3 / "el3_m1_number.json").read_text())
    assert abs(rows[2]["G3"]["cross M1"] - num["G3_cross_M1"]) < 1e-14
    assert abs(rows[2]["F3"]["cross M1"] - num["F3_cross_M1"]) < 1e-14
    assert abs(rows[2]["A3"]["cross M1"] - num["A_M1"]) < 1e-14
    v = rec["values"]
    assert abs(v["G3 cross"]["value"] - 0.032569625) < 2e-9 and v["G3 cross"]["u"] < 1e-8
    assert abs(v["F3 cross"]["value"] + 0.053639571) < 2e-9 and v["F3 cross"]["u"] < 1e-8
    assert abs(v["A3 cross"]["value"] - 0.150200149) < 2e-9 and v["A3 cross"]["u"] < 1e-7
    assert abs(v["A3 direct"]["value"] + 49.918358656) < 2e-8 and v["A3 direct"]["u"] < 1e-4
    chk = json.loads((W3 / "el3_m1_labels_check.json").read_text())["rows"]
    assert all(abs(r["F3 direct - T"]) < 1e-9 for r in chk) and abs(chk[-1]["F3 direct - T"]) < 1e-12


# ---- a brick for the other two channels (helium/w3/el3_sym_sources.py) ------------------------------------------
def test_the_signed_vectors_are_el3_pl3_for_minus_plus_and_vanish_where_they_must(small_state):
    """(sigma, tau) = (-1, +1) is el3_pl3.source_vectors; (+1, +1) and (-1, -1) vanish for an antisymmetric psi on a
    rule symmetric in the electrons; (+1, -1), what item 1 needs, does not."""
    import de_states as de
    import el3_pl3
    import el3_sym_sources as es
    import quadrature as qd
    from pstate import pstate_set
    rule = qd.symmetric_rule(6)
    pb = pstate_set(2, "5/2", "4/5") + pstate_set(2, "4/5", "5/2")
    db = de.de_set(2, "5/2", "4/5", "11", -1) + de.de_set(2, "5/2", "4/5", "12", -1)
    ref = el3_pl3.source_vectors(small_state, pb, db, rule)
    got = es.source_vectors_signed(small_state, pb, db, rule, -1, 1)
    z1 = es.source_vectors_signed(small_state, pb, db, rule, 1, 1)
    z2 = es.source_vectors_signed(small_state, pb, db, rule, -1, -1)
    new = es.source_vectors_signed(small_state, pb, db, rule, 1, -1)
    for k in ("u", "v", "w", "d", "S", "t"):
        size = np.max(np.abs(ref[k]))
        assert np.max(np.abs(got[k] - ref[k])) < 1e-12 * size
        assert np.max(np.abs(z1[k])) < 1e-12 * size and np.max(np.abs(z2[k])) < 1e-12 * size
        assert np.max(np.abs(new[k])) > 0.1 * size


def test_the_stored_trial_of_the_difference_sources():
    """A small row on exchange-symmetric functions against the state's label constants by channel: the smooth sums
    (G_3, F_3) close; the A_3 sums short, as a basis without steep rungs must leave them."""
    rec = json.loads((W3 / "el3_sym_sources_trial.json").read_text())
    row, tgt = rec["row"], rec["targets"]
    for k in ("G3 E2", "G3 E1E3"):                  # measured: -0.14 % and +0.10 %
        assert abs(row[k] / tgt[k] - 1) < 5e-3, k
    for k in ("F3 E2", "F3 E1E3"):                  # measured: -4.6 % and +9.3 % (60 and 93 functions, no steep rungs)
        assert abs(row[k] / tgt[k] - 1) < 0.15, k
    for k in ("A3 E2", "A3 E1E3"):
        assert 0.0 < row[k] / tgt[k] < 1.0 + 1e-9, k
    assert row["lowest omega P"] > 0 and row["lowest omega D"] > 0
