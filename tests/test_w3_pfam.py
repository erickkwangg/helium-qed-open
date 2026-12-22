"""W3 run 12 (2^3P begins): the three families of intermediate states of a 3P^o state (helium/w3/pfam.py)
and rules A2P and G3P (helium/w3/el2_p_a2.py). Marked slow: about three minutes (SymPy, quadrature)."""
import json
import pathlib
import sys

import numpy as np
import pytest
import sympy as sp

pytestmark = pytest.mark.slow

ROOT = pathlib.Path(__file__).resolve().parents[1]
W3 = ROOT / "helium" / "w3"
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import de_states as de  # noqa: E402
import el2_p_a2  # noqa: E402
import pe_states as pe  # noqa: E402
import pfam  # noqa: E402
import quadrature as qd  # noqa: E402
from states import solve_state  # noqa: E402

fs = pfam.family_set


def test_tensors_are_the_ones_of_the_exact_matrices():
    """A_im = eps_imj n_j with n = r1 x r2 (pe_states), so A_im A_im = 2 n.n; the D tensors are de_states';
    the trace part contracts to 3. These are the 'contraction' numbers of pfam.FAMILIES."""
    v1, v2, n = pe._vectors()
    A = pfam.tensor_sympy("A")
    eps = sp.MutableDenseNDimArray.zeros(3, 3, 3)
    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        eps[i, j, k], eps[i, k, j] = 1, -1
    for i in range(3):
        for m in range(3):
            assert sp.expand(A[i, m] - sum(eps[i, m, j] * n[j] for j in range(3))) == 0
    assert sp.expand(sum(A[i, m] ** 2 for i in range(3) for m in range(3)) - 2 * n.dot(n)) == 0
    for kind in ("11", "22", "12"):
        assert sp.expand(pfam.tensor_sympy(kind) - de.tensor(kind)) == sp.zeros(3, 3)
    assert sum(pfam.tensor_sympy("d")[i, m] ** 2 for i in range(3) for m in range(3)) == 3


def test_divergence_forms():
    """d_e,i (T_im phi) in the form the lean sums use, for every tensor and both electrons (SymPy, exact)."""
    for kind in pfam.KINDS:
        assert set(pfam.divergence_forms(kind)) == {0}, kind


def _small_bases():
    return {"S": fs("S", 2, "3/5", "2") + fs("S", 2, "5/2", "5/2"),
            "Pe": fs("Pe", 1, "3/5", "2") + fs("Pe", 2, "5/2", "5/2"),
            "D": (fs("D", 1, "3/5", "2", "11") + fs("D", 1, "2", "3/5", "11") + fs("D", 2, "5/2", "5/2", "12")
                  + fs("D", 1, "3/5", "2", "12"))}


def test_lean_source_vectors_against_brute_force():
    """a_N and b_N of pfam.source_vectors against sums over the same points with B_N,im built entry by entry
    and its divergences taken by central differences (not an accurate quadrature: 2700 points)."""
    st = solve_state("2^3P", 3)
    r1, r2, r, w = qd.symmetric_rule(4)[:4]
    sel = slice(0, r1.size, 97)
    rule = (r1[sel], r2[sel], r[sel], w[sel])
    for fam, basis in _small_bases().items():
        lean = pfam.source_vectors(st, fam, basis, rule)
        bf = pfam.brute_force(st, fam, basis, rule)
        assert np.max(np.abs(lean["b"] - bf["b"])) <= 1e-12 * np.max(np.abs(bf["b"])), fam
        assert np.max(np.abs(lean["a"] - bf["a"])) <= 1e-6 * np.max(np.abs(bf["a"])), fam       # seen: 7e-9 or better
        assert np.allclose(lean["a"], lean["a_p3"] + lean["a_K"], rtol=0, atol=1e-14 * np.max(np.abs(lean["a"])))


def test_contractions_against_the_exact_overlap_matrices():
    """sum_im <B_N,im|B_M,im> by quadrature is 3, 2, 1 times the stored exact overlap matrix of the 3S^e,
    3P^e, 3D^e family: the factors 1/c_f of the response are measured here, not assumed."""
    rule = qd.symmetric_rule(8)[:4]
    bases = {"S": fs("S", 1, "3/5", "2") + fs("S", 2, "5/2", "5/2"),
             "Pe": fs("Pe", 1, "3/5", "2") + fs("Pe", 1, "5/2", "5/2"),
             "D": fs("D", 1, "3/5", "2", "11") + fs("D", 1, "5/2", "5/2", "12") + fs("D", 0, "2", "3/5", "11")
             + fs("D", 0, "3/5", "2", "12")}
    for fam, basis in bases.items():
        Sq = pfam.quadrature_overlap(fam, basis, rule)
        S = pfam.exact_components(fam, basis)[0]
        Se = np.array([[float(S[i, j].p) / float(S[i, j].q) for j in range(len(basis))] for i in range(len(basis))])
        c = pfam.FAMILIES[fam]["contraction"]
        scale = np.sqrt(np.outer(np.diag(Se), np.diag(Se)))
        assert np.max(np.abs(Sq - c * Se) / scale) < 1e-6, fam                      # seen: 3e-8, 3e-8, 8e-8


def test_dipole_sum_rules_of_the_p_state():
    """The dipole vector of 2^3P over the three families: Thomas-Reiche-Kuhn gives the two electrons; each
    family's closure is below the direct norm of its part of d psi and close to it; the lowest 3S^e
    pseudostate is 2^3S, below the reference state; the lowest 3P^e one is 2p^2, the lowest 3D^e one 3^3D."""
    st = solve_state("2^3P", 4)
    rule = qd.symmetric_rule(8)[:4]
    norms = pfam.channel_norms(st, rule)
    om = 3
    bases = {"S": fs("S", om + 1, "3/5", "2") + fs("S", om + 1, "5/2", "5/2"),
             "Pe": fs("Pe", om, "3/5", "2") + fs("Pe", om, "5/2", "5/2"),
             "D": (fs("D", om, "3/5", "2", "11") + fs("D", om, "2", "3/5", "11") + fs("D", om, "5/2", "5/2", "11")
                   + fs("D", om, "3/5", "2", "12") + fs("D", om, "5/2", "5/2", "12"))}
    res = pfam.dipole_weights(st, bases, rule, workers=2)
    trk = sum((2 / 3) * float(np.sum(w / omg)) for omg, w, _ in res.values())
    assert abs(trk - 2) < 5e-5                                                    # seen: -5.5e-6
    for fam, (omg, w, closure) in res.items():
        assert 0.95 * norms[fam] < closure < norms[fam], fam                      # seen: 0.976 to 0.979
    assert abs(res["S"][0].min() - (-0.04207)) < 2e-4                              # E(2^3S) - E(2^3P)
    assert abs(res["Pe"][0].min() - 1.4227) < 5e-3                                 # 2p^2 3P^e at -0.7105
    assert abs(res["D"][0].min() - 0.0776) < 5e-3                                  # 3^3D at -2.0556
    # the three parts of d psi add up to <P^2> = 2 <T> + 2 <p1.p2>, which is below 2 <T> + ... only as a sum
    assert abs(norms["S"] + norms["Pe"] + norms["D"] - norms["P2"]) < 1e-12


def test_rules_a2p_g3p_logic_on_made_up_rows():
    rows = [dict(omega=o, order=n, A2=1 + o * 1e-3 + n * 1e-5, p4=2.0, cross=0.1 + o * 1e-4, K=0.2,
                 G3=0.5 + o * 1e-6, norm_rel=1e-10, T_minus_exact=1e-9) for o, n in el2_p_a2.NEED]
    ops = {k: {"ours": 0.3, "u": 1e-7} for k in el2_p_a2.INPUTS}
    r = el2_p_a2.apply_rules(rows, ops=ops, energies={16: -2.1, 18: -2.1000001})
    assert r["A2_direct"]["value"] == pytest.approx(1 + 10e-3 + 12e-5)
    assert r["A2_direct"]["u"] == pytest.approx(2 * 2e-3 + 2e-5)
    assert r["G3"]["u"] == pytest.approx(2 * 2e-6)
    p4 = el2_p_a2.p4_global(-2.1000001, 2.0, {k: 0.3 for k in el2_p_a2.INPUTS})
    assert r["A2"]["value"] == pytest.approx(0.5 * (p4 + 0.1 + 10e-4 + 0.2))
    rows[1]["T_minus_exact"] = 2e-7
    bad = el2_p_a2.apply_rules(rows, ops=ops, energies={16: -2.1, 18: -2.1000001})
    assert all(bad[k]["value"] is None for k in ("A2", "A2_direct", "G3"))
    assert el2_p_a2.apply_rules(rows[:3])["A2"]["value"] is None


def test_stored_outcome_of_rules_a2p_g3p():
    """The stored outcome is the rule applied to the stored rows; the two routes to A_2 agree within the sum
    of their u (the rule's own consistency condition)."""
    out = json.loads((W3 / "el2_a2_g3_23P.json").read_text())
    again = el2_p_a2.apply_rules(out["rows"])
    for key in ("A2", "A2_direct", "G3"):
        assert out["rules"][key]["value"] == pytest.approx(again[key]["value"], rel=1e-14)
        assert out["rules"][key]["u"] == pytest.approx(again[key]["u"], rel=1e-9)
    a2 = out["rules"]["A2"]
    assert abs(a2["global_minus_direct"]) <= a2["sum_of_the_two_u"]
    assert all(abs(r["norm_rel"]) <= 1e-8 and abs(r["T_minus_exact"]) <= 1e-7 for r in out["rows"])


def test_dipole_kernels_in_sympy():
    """K1 and K2 of pfam.dipole_terms against the Cartesian derivative, for every tensor (exact)."""
    for kind in pfam.KINDS:
        assert set(pfam.dipole_forms(kind)) == {0}, kind


def test_exact_dipole_vector_against_quadrature():
    """b_N from rational Hylleraas integrals against the same vector by quadrature (order 8), for the three
    families: this fixes the sign of the exchange term and of sigma in the exact route."""
    st = solve_state("2^3P", 3)
    rule = qd.symmetric_rule(8)[:4]
    for fam, basis in _small_bases().items():
        bq = pfam.source_vectors(st, fam, basis, rule, workers=2)["b"]
        bx = np.array([float(v.mid()) for v in pfam.dipole_vector_exact(basis, st)])
        assert np.max(np.abs(bq - bx)) <= 1e-6 * np.max(np.abs(bx)), fam          # seen at order 10: 2.5e-10


def test_stored_trial_row_of_pl2_of_23p():
    """The stored trial row with the exact b (diagnostics, no value): its sum rules and built-in checks."""
    row = json.loads((W3 / "el2_p_trial_rows" / "S6_O4_r11_xb.json").read_text())
    assert "no value" in row["label"]
    assert abs(row["trk"] - 2) < 1e-6
    assert row["sum_w"] < row["channel_norms"]["P2"] and row["sum_w"] > 0.9999 * row["channel_norms"]["P2"]
    assert 0.999 * row["Z_Q1"] < row["sum_w_omega"] < row["Z_Q1"]
    assert abs(row["closure_ab"] / row["A2_own"] - 1) < 1e-3
    for fam, part in row["families"].items():
        assert part["check1_b_quadrature_error"] < 1e-6, fam
        assert part["check2_J_quadrature_b_relative"] < 1e-6, fam
        assert part["sum_w"] < row["channel_norms"][fam]
    # with our own four constants the large-k form describes the row: |k P_L2 - form| falls with k
    k = np.array(row["kgrid"])
    rest = np.abs(np.array(row["k_PL2_minus_large_k_form"]))
    assert rest[k == 1000][0] < 0.02 and rest[k == 1e4][0] < 0.005


def test_paper_identities_for_a_p_reference_state():
    """YPP18's two angular identities for a 3P^o state hold as printed (helium/w3/el3_p_identity.py): the
    split of j^i phi^k, whose three norms carry the factors 1/3, 1/2, 1/4 (pfam's 1/3, 1/2 and 1 for half of
    Psi_2), and the rank-3 identity of label `30`, which sends the <T G T> term to 3P^o, 3D^o and 3F^o."""
    import el3_p_identity as ident
    assert set(ident.vector_identity()) == {0}
    resid, props = ident.rank3_identity()
    assert len(resid) == 27 and set(resid) == {0}
    assert set(props) == {0}


def test_pfam_factors_are_the_papers():
    """1/c_f of pfam.FAMILIES is the paper's factor of each part: 1/3 for Psi_0, 1/2 for Psi_1, and 1/4 for
    Psi_2 = twice the symmetric traceless part (so 1 for the part itself)."""
    assert [1 / pfam.FAMILIES[f]["contraction"] for f in ("S", "Pe", "D")] == [1 / 3, 1 / 2, 1]
