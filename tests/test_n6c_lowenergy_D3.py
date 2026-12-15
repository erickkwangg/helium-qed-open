"""Task N6c, step 3 (checker, run 3): the two-electron low-excitation correction D3, and PYP21 Table 4 read by the checker.

Fast checks: the double commutator [H, [H, x1]] = dV/dx1 for the two-electron Hamiltonian (the sum rule's basis), the
cancellation of the e-e force in the total dipole, the r-space regularization on the hydrogenic test (Frullani,
exact), and the committed results of n6c_lowenergy_D3.py and n6c_compare_pyp21.py.
"""

import json
import pathlib

import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
D = ROOT / "helium" / "derivation" / "n6c"
ALPHA = 1 / 137.035999084


def test_double_commutator_two_electron():
    xs = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    x1, y1, z1, x2, y2, z2 = xs
    Z = sp.Symbol("Z", positive=True)
    r1 = sp.sqrt(x1**2 + y1**2 + z1**2)
    r2 = sp.sqrt(x2**2 + y2**2 + z2**2)
    r12 = sp.sqrt((x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2)
    V = -Z / r1 - Z / r2 + 1 / r12
    psi = sp.Function("psi")(*xs)

    def H(f):
        return -sp.Rational(1, 2) * sum(sp.diff(f, v, 2) for v in xs) + V * f

    inner = lambda f: H(x1 * f) - x1 * H(f)  # noqa: E731
    double = H(inner(psi)) - inner(H(psi))
    assert sp.simplify(sp.expand(double - sp.diff(V, x1) * psi)) == 0
    assert sp.simplify(sp.diff(1 / r12, x1) + sp.diff(1 / r12, x2)) == 0


def test_r_space_regularization_hydrogenic():
    r = sp.Symbol("r", positive=True)
    parts = [(sp.Rational(1, 2) * (1 - r / 2) ** 2, 1), (-sp.Rational(1, 2), 2)]
    cks = [(sp.expand(sp.diff(P, r) - a * P), a) for P, a in parts]
    assert sum(c.subs(r, 0) for c, _ in cks) == 0
    I4 = 0
    for c, a in cks:
        poly = sp.Poly(sp.expand((c - c.subs(r, 0)) / r), r)
        I4 += sum(coef * sp.factorial(m) / sp.Integer(a) ** (m + 1) for (m,), coef in poly.terms())
        I4 += -c.subs(r, 0) * sp.log(a)
    assert sp.simplify(sp.Rational(2, 3) * I4 - sp.Rational(1, 3) * (sp.Rational(5, 4) - 2 * sp.log(2))) == 0


def test_committed_D3():
    res = json.loads((D / "n6c_lowenergy_D3.json").read_text())
    assert all(res["A"][k] for k in ("A1", "A2", "A4")) and res["A"]["A3_max_err"] < 1e-20
    for state in ("2^3S", "2^3P"):
        for om in (8, 10):
            o = res[f"{state}_Omega{om}"]["NQ12"]
            assert abs(o["norm_rel"]) < 1e-12
            assert abs(o["V"] - 2 * o["E"]) < 1e-7                      # virial theorem
            assert abs(o["cusp_Zprime"] - 2) < 1e-4
            assert abs(o["D3_A"] - (o["D3_nuc"] + o["D3_eeA"])) < 1e-12
            assert abs(o["dE_A"] + 2 / 3 * ALPHA * o["D3_A"]) < 1e-12
        a, b = res[f"{state}_Omega8"]["NQ12"], res[f"{state}_Omega8"]["NQ16"]
        assert abs(a["D3_A"] - b["D3_A"]) < 1e-4
        a10 = res[f"{state}_Omega10"]["NQ12"]
        assert abs(a["dE_A"] - a10["dE_A"]) < 2e-5
    assert 0.0030 < res["2^3S_Omega10"]["NQ12"]["dE_A"] < 0.0037


def test_committed_pyp21_comparison():
    cmp_ = json.loads((D / "n6c_compare_pyp21.json").read_text())
    assert len(cmp_["transcription"]) == 16 and all(r["agree"] for r in cmp_["transcription"])
    assert len(cmp_["computed"]) == 16 and all(r["agree"] for r in cmp_["computed"])


def test_committed_comparison_with_p065():
    cmp_ = json.loads((D / "n6c_compare_D3.json").read_text())
    rows = {r["item"]: r for r in cmp_["rows"]}
    assert len(rows) == 15 and sum(r["agree"] for r in rows.values()) == 10
    assert rows["(d) 2^3S dE"]["agree"] and rows["(d) 2^3P dE within the claim's Omega change"]["agree"]
    assert not rows["(d) 2^3P core"]["agree"]
    hyp = cmp_["cusp_hypothesis"]["predictions"]
    assert abs(hyp["2^3S Omega 8 -> 10 change of dE"]["predicted"] + 1.8e-5) < 0.1e-5
    assert abs(hyp["2^3P Omega 8 -> 10 change of dE"]["predicted"] + 8.5e-5) < 0.2e-5
    assert abs(hyp["2^3S core term, Omega = 10"]["predicted"] + 1.0068) < 1e-4
