"""Tests of W5 stage D1 part 2, steps 2 and 2b (helium/w5/d1_chi_hard.py, d1_chi_sym.py) and their comparison
(compare_d1_chi.py): chi of delta H_3 in d dimensions from its own amplitude (NOTES 45b, 46).
The rerun of the scripts is marked slow; the other tests are fast."""

import json
import pathlib
import random
import shutil
import subprocess
import sys
from fractions import Fraction

import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

EPS = sp.Symbol("epsilon")
S = sp.symbols("s11 s22 s12 s13 s23")
s11, s22, s12, s13, s23 = S
Q1Q2 = s12 - s13 - s22 + s23


def load(name):
    return json.loads((W5 / name).read_text())


def sym(x):
    return sp.sympify(x, locals={"epsilon": EPS})


def form(d):
    return sp.expand(sum(sym(d["coefficients"][str(s)]) * s for s in S))


def test_committed_values_and_checks():
    hard = load("d1_chi_hard.json")
    c = hard["checks"]
    # step 2 as produced: checks 1-4 and 7 pass; 5 and 6 fail (one ordering's kernel is not a multiple of q1.q2)
    assert all(c[k] for k in c if not k.startswith(("5_", "6_"))) and len(c) == 7
    assert not c["5_lam2_is_chi_times_q1.q2"] and not c["6_chi_pole_is_our_-1/3"]
    assert all(hard["pole_free"].values())
    # the pieces add up to the total, at lam^0 (zero) and at lam^2
    assert sp.simplify(sum(sym(v) for v in hard["T1_lam0_pieces"].values())) == 0
    total = form(hard["T1_lam2_total"])
    assert sp.simplify(total - sum(form(v) for v in hard["T1_lam2_pieces"].values())) == 0
    # the kernel is X q1.q2 + f11 (p2^2 - 1), f11 = step 1's F1 slope
    f11 = sym(load("d1_chi_engine.json")["F1_minus_F1_0_exact"]["Q^1"])
    X = sym(hard["T1_lam2_total"]["coefficients"]["s12"])
    assert sp.simplify(total - X * Q1Q2 - f11 * (s22 - s11)) == 0
    # step 2b: all checks pass, chi = X - f11 exactly, and its Laurent coefficients
    s = load("d1_chi_sym.json")
    assert s["all_checks_pass"] and len(s["checks"]) == 7
    chi = sym(s["chi_exact_in_eps"])
    assert sp.simplify(chi - (X - f11)) == 0
    assert sp.simplify(chi - sym(s["chi_at_rest_external"])) == 0
    lau = sp.series(chi, EPS, 0, 2).removeO()
    assert lau.coeff(EPS, -1) == sp.Rational(-1, 3) and lau.coeff(EPS, 0) == sp.Rational(1, 6)
    assert lau.coeff(EPS, 1) == sp.Rational(-4, 3)
    # the comparison
    cmp_ = load("compare_d1_chi.json")
    assert cmp_["all_rows_equal"] and len(cmp_["rows"]) == 6
    assert cmp_["sources"]["fragments_found"] == cmp_["sources"]["fragments"] == 7
    assert all(cmp_["sources"]["sha256_equals_C8"].values())


def test_self_energy_against_feynman_parameters():
    """A second route to the hard-region self-energy: Sigma = (1/(4 eps)) int_0^1 dx [(2 - D)(1 - x) p + D] Delta^-eps,
    Delta = x^2 - w x (1 - x), Taylor-expanded in w under the integral (Beta functions). Shares no code with the
    engine's expansion around t and its J table."""
    import d1_chi_hard as h

    nw = 3
    Ac, Bc = h.self_energy(nw)
    D = 4 - 2 * EPS
    for n in range(nw + 1):
        poch = sp.rf(EPS, n) / sp.factorial(n)  # binom(-eps, n) (-1)^n
        a = 1 - 2 * EPS - n

        def beta(j):  # int_0^1 x^(-2 eps - n) (1 - x)^(n + j) dx
            return sp.factorial(n + j) / sp.rf(a, n + j + 1)
        A_fp = (2 - D) / (4 * EPS) * poch * beta(1)
        B_fp = D / (4 * EPS) * poch * beta(0)
        assert sp.simplify(Ac[n] - A_fp) == 0, n
        assert sp.simplify(Bc[n] - B_fp) == 0, n
    # on-shell constants: dm = 3/(4 eps) + 1 and dZ = -dm through eps^0 (the textbook one-loop values in alpha/pi)
    hard = load("d1_chi_hard.json")["renormalization"]
    dm = sp.series(sym(hard["dm"]), EPS, 0, 1).removeO()
    assert sp.expand(dm - (sp.Rational(3, 4) / EPS + 1)) == 0
    assert sp.simplify(sym(hard["dZ"]) + sym(hard["dm"])) == 0


def test_symmetrization_with_explicit_vectors():
    """(W + W')/2 = -q1.q2 on the energy shell, with explicit rational 3-vectors (Euclidean), not the symbol map;
    and the removed part f11 (W + q1.q2) vanishes at p1 = p3 = 0."""
    rng = random.Random(7)
    for _ in range(20):
        a, b, c = (Fraction(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(3))
        p1, p3 = (a, b, c), (a, b, -c)  # |p1| = |p3|
        p2 = tuple(Fraction(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(3))
        p2p = tuple(x + z - y for x, y, z in zip(p1, p2, p3))
        dot = lambda u, v: sum(x * y for x, y in zip(u, v))  # noqa: E731
        sub = lambda u, v: tuple(x - y for x, y in zip(u, v))  # noqa: E731
        Wv = dot(p1, p1) - dot(p2, p2)       # p2^2 - 1 = E^2 - |p2|^2 - 1 = |p1|^2 - |p2|^2
        Wp = dot(p1, p1) - dot(p2p, p2p)
        q1q2 = -dot(sub(p1, p2), sub(p2, p3))  # the 4-vector product of two spatial vectors
        assert (Wv + Wp) / 2 == -q1q2
        # the relabelling swaps q1 and q2
        assert sub(p1, p2p) == sub(p2, p3) and sub(p2p, p3) == sub(p1, p2)
    # at p1 = p3 = 0: W = -|p2|^2 and q1.q2 = |p2|^2, so W + q1.q2 = 0
    p2 = (Fraction(1, 3), Fraction(-2, 7), Fraction(5, 2))
    assert -sum(x * x for x in p2) + sum(x * x for x in p2) == 0


@pytest.mark.slow
def test_rerun_reproduces(tmp_path):
    # the same layout as the repository, since compare_d1_chi reads C8's hashes through helium/checks/c8
    work = tmp_path / "helium" / "w5"
    work.mkdir(parents=True)
    for name in ("d1_chi_engine.py", "d1_chi_engine.json", "d1_chi_hard.py", "d1_chi_sym.py", "compare_d1_chi.py",
                 "d7_matching.json"):
        shutil.copy(W5 / name, work / name)
    shutil.copytree(ROOT / "helium" / "checks" / "c8", tmp_path / "helium" / "checks" / "c8")
    r = subprocess.run([sys.executable, str(work / "d1_chi_hard.py")], capture_output=True, text=True, timeout=1200)
    assert r.returncode == 1  # as committed: checks 5 and 6 fail, since they test one ordering's kernel (NOTES 46c)
    for name in ("d1_chi_hard.json", "d1_chi_hard_output.txt"):
        assert (work / name).read_text() == (W5 / name).read_text(), name
    r = subprocess.run([sys.executable, str(work / "d1_chi_sym.py")], capture_output=True, text=True, timeout=300)
    assert r.returncode == 0
    for name in ("d1_chi_sym.json", "d1_chi_sym_output.txt"):
        assert (work / name).read_text() == (W5 / name).read_text(), name
    r = subprocess.run([sys.executable, str(work / "compare_d1_chi.py")], capture_output=True, text=True, timeout=300)
    assert r.returncode == 0
    ours = json.loads((work / "compare_d1_chi.json").read_text())
    assert ours["rows"] == load("compare_d1_chi.json")["rows"] and ours["all_rows_equal"]
