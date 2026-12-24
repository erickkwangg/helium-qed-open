"""W3c run 34: rule HE-EL, E_L(2³S) = E_L1 + E_L2 + E_L3 and how the three u combine (he_el.py; NOTES.md section 46).

Fast: synthetic steps, the stored outputs' term names, the stored energies of psi and rule HI-E's printed values. Nothing
here forms the sum of the three parts.
"""
import os
import re
import sys

import mpmath as mp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
W3C = os.path.join(ROOT, "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import he_el  # noqa: E402


def test_u_psi_takes_the_largest_of_its_three_terms():
    with mp.workdps(30):
        _u_psi_cases()


def _u_psi_cases():
    m = mp.mpf
    # cancelling parts, each geometric (ratio -0.2): the sum's own last step is tiny
    steps = {"a": (m(1), m("-0.2")), "b": (m(-1), m("0.21"))}
    u, info = he_el.u_psi(steps)
    assert abs(info["D6"]) < m("1e-20") and abs(info["D7"] - m("0.01")) < m("1e-20")
    t = m("0.2") * m("0.2") / m("0.8") + m("0.21") * m("0.21") / m("0.79")
    assert abs(info["candidates"]["parts_tails"] - 2 * t) < m("1e-20")
    assert u == max(info["candidates"].values()) and abs(u - 2 * t) < m("1e-20")
    # one part, geometric: the non-geometric branch |D6| + |D7| binds
    u1, info1 = he_el.u_psi({"a": (m(1), m("-0.4"))})
    assert abs(u1 - m("1.4")) < m("1e-20")
    # a part that is not geometric (|r| > 1/2) contributes |D6| + |D7| to the tails
    u2, info2 = he_el.u_psi({"a": (m(1), m("0.9")), "b": (m(-1), m("-0.9"))})
    assert abs(info2["t"]["a"] - m("1.9")) < m("1e-20") and abs(u2 - m("7.6")) < m("1e-20")


def test_term_names_are_each_rules_terms():
    """REST and PSI_TERM together are exactly the u terms each rule prints (the stored outputs)."""
    def names(fname, pattern, sep):
        text = open(os.path.join(W3C, fname), encoding="utf-8").read()
        line = re.search(pattern, text).group(1)
        return {item.strip().split(" ")[0] for item in line.split(sep) if item.strip()}
    got = {"E_L1": names("he_el1_output.txt", r"u terms \(in I1, then in E_L1\): (.*)", ";"),
           "E_L2": names("he_el2_output.txt", r"u terms: (.*)", ","),
           "E_L3": names("he_el3_output.txt", r"u terms: (.*)", ",")}
    for p, g in got.items():
        assert g == set(he_el.REST[p]) | {he_el.PSI_TERM[p]}, (p, g)
        assert he_el.PSI_TERM[p] not in he_el.REST[p]


def test_parts_rows_share_psi():
    spread, ok = he_el.same_psi()
    assert ok and set(spread) == {5, 6, 7, "7v"}


def test_hion_values_parse_and_add_up():
    he = he_el.hion()
    assert abs(he["E_L"][0] - mp.mpf("-785.107921239")) < mp.mpf("1e-9") and he["E_L"][1] == mp.mpf("0.211")
    assert abs(he["E_L1"][0] + he["E_L2"][0] + he["E_L3"][0] - he["E_L"][0]) < mp.mpf("1e-8")


def test_omega8_reading_parses():
    assert abs(he_el.omega8_reading() - mp.mpf("0.143191")) < mp.mpf("1e-12")
