"""Tests for check C8 (helium/checks/c8/c8_hydrogenic.py): PYP21's hydrogenic inputs against
independent hydrogen-theory references."""
import importlib.util
import os

import pytest
import sympy as sp
from flint import arb

HERE = os.path.dirname(__file__)
DIR = os.path.join(HERE, "..", "helium", "checks", "c8")
PATH = os.path.join(DIR, "c8_hydrogenic.py")
spec = importlib.util.spec_from_file_location("c8_hydrogenic", PATH)
c8 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c8)
R = sp.Rational


def test_main_without_sources(capsys):
    res = c8.main(["c8_hydrogenic.py"])
    assert res["B50"] and res["normalization"] and res["A6i"] and res["beta"] and res["VP"]
    assert res["VP1"] and res["centroid"]
    assert res["MvR00_decimal_differs"] is True    # documented difference F3
    assert res["C40"] is None                      # the mechanical C40 readings need the sources
    assert res["second_reading"] is True           # agrees with C0's hand transcription
    assert "Source check SKIPPED" in capsys.readouterr().out


def test_committed_output_summary():
    text = open(os.path.join(DIR, "c8_hydrogenic_output.txt")).read()
    assert "Source files: 8, SHA-256 confirmed." in text
    assert "Cited lines: %d quotes, all found on their lines." % len(c8.QUOTES) in text
    assert text.count("minus hand reading of CODATA22: 0") == 4
    for line in ["  B50             match", "  C40             match (exact)", "  A6i             match",
                 "  normalization   match", "  second_reading  agrees",
                 "  VP1             match (q^2 and q^4 terms; leading term also EGS01)"]:
        assert line in text


def test_latex_bracket_reads_both_styles_and_is_sensitive():
    a4 = c8.a4
    pyp = r"\bigg[ -{{568\,{a_4}}\over{9}}+{{85\,\zeta(5)}\over{24}} -{{84\,071\,\zeta(3)}\over{2304}}" \
          r" -{{71\,\ln ^{4}2}\over{27}} +{679\,441\over93\,312} \bigg]\,,"
    want = -R(568, 9) * a4 + R(85, 24) * sp.zeta(5) - R(84071, 2304) * sp.zeta(3) \
        - R(71, 27) * sp.log(2)**4 + R(679441, 93312)
    assert sp.expand(c8.latex_bracket(pyp) - want) == 0
    mvr = r"\frac {679441}{93312}-\frac {252251}{9720}\pi^2 +\frac {4787}{108}\pi^2 \log 2" \
          r" -\frac {121}{72} \zeta _3 \pi^2 - \frac {71}{27}\log ^4 2 \approx 0.417508,"
    want2 = R(679441, 93312) - R(252251, 9720) * sp.pi**2 + R(4787, 108) * sp.pi**2 * sp.log(2) \
        - R(121, 72) * sp.zeta(3) * sp.pi**2 - R(71, 27) * sp.log(2)**4
    assert sp.expand(c8.latex_bracket(mvr) - want2) == 0
    # one changed digit is caught
    assert sp.expand(c8.latex_bracket(pyp.replace("568", "569")) - want) != 0


def test_c40_value_and_mvr_decimal():
    c40 = c8.to_arb(c8.C40_CODATA22_HAND)
    assert arb("0.4175037695803").overlaps(c40) or abs(c40 - arb("0.4175037695803")) < arb("1e-12")
    diff = c40 - arb(c8.MVR00_C40_DECIMAL)
    assert arb("-4.3e-6") < diff < arb("-4.1e-6")


def test_beta_sign_decides_a60():
    total = sp.expand((c8.HEP_SE + c8.HEP_L) * sp.pi / c8.Zs**6)
    a60 = sp.Poly(sp.expand(total.subs(c8.lnZa, -c8.Lsym / 2)), c8.Lsym).coeff_monomial(1)
    good = c8.to_arb(a60.subs(c8.beta, R(-2725990948, 10**8)))
    bad = c8.to_arb(a60.subs(c8.beta, R(2725990948, 10**8)))
    assert abs(good - arb("-30.92414946")) < arb("2e-8")
    assert abs(bad - arb("-30.92414946")) > arb("50")


def test_vp_needs_the_one_over_pi():
    unit = c8.Zs**6 / (sp.pi * c8.n**3)
    with_pi = sp.expand(sp.expand_func(c8.UE_PYP21R_PRINTED / sp.pi / unit))
    as_printed = sp.expand(sp.expand_func(c8.UE_PYP21R_PRINTED / unit))
    assert with_pi.coeff(c8.Lsym) == -R(2, 15)
    assert sp.simplify(as_printed.coeff(c8.Lsym) + 2 * sp.pi / 15) == 0


@pytest.mark.skipif(not os.environ.get("C8_SOURCES"), reason="needs the arXiv LaTeX sources (C8_SOURCES=DIR)")
def test_sources_reproduce_committed_output(capsys):
    res = c8.main(["c8_hydrogenic.py", os.environ["C8_SOURCES"]])
    assert res["C40"] is True
    out = capsys.readouterr().out
    assert out == open(os.path.join(DIR, "c8_hydrogenic_output.txt")).read()
