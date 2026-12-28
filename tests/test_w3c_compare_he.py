"""W3c run 125: the step-6 comparison script (helium/checks/w3c/compare_he.py, NOTES.md section 142), before its run.

No reference value and no claim of W3's is read here: the target rows are counted by location only, the lead's quotes
are tested on a temporary file, and 2³P's printout is rule HE2P-EL's on synthetic parts. Under 1 s. W3c run 137 added
one test that reads the target rows through compare_he.references, as the comparing run will, and asserts only booleans
and the quantities' names, so no reference value is printed, even on a failure (NOTES.md section 156's last bullet).
"""
import os
import sys
from decimal import Decimal

import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import compare_he as c  # noqa: E402


def test_quotes_in_three_forms():
    assert c.quote_value("−804.352 with u 0.922") == (Decimal("-804.352"), Decimal("0.922"))
    assert c.quote_value("−45.13 ± 0.05") == (Decimal("-45.13"), Decimal("0.05"))
    assert c.quote_value("−1 095.011(15)") == (Decimal("-1095.011"), Decimal("0.015"))
    assert c.quote_value("319.30 2(4)") == (Decimal("319.302"), Decimal("0.004"))
    assert c.quote_value("1.5 × 10^-3 ± 2e-4") == (Decimal("0.0015"), Decimal("0.0002"))
    assert c.quote_value("1.5 × 10⁻³ ± 2 × 10⁻⁴") == (Decimal("0.0015"), Decimal("0.0002"))
    with pytest.raises(ValueError):
        c.quote_value("about 804")


def test_verdict_thresholds():
    U = Decimal("1")
    assert c.verdict(Decimal("1"), U) == "agree"
    assert c.verdict(Decimal("-2.9"), U) == "in between"
    assert c.verdict(Decimal("3.01"), U) == "disagree"


def test_ours_for_2S_from_rule_HE_EL_printout():
    got = c.parse_ours(open(os.path.join(HERE, "he_el_output.txt"), encoding="utf-8").read(), "2^3S")
    assert sorted(got) == sorted((t, "2^3S") for t in c.TERMS)
    assert got[("E_L", "2^3S")] == (Decimal("-804.351733"), Decimal("0.922"), True)
    assert got[("E_L2", "2^3S")][:2] == (Decimal("335.790041"), Decimal("0.361"))
    assert all(ok for _, _, ok in got.values())


def test_ours_for_2P_on_rule_HE2P_EL_format():
    """The parser on rule HE2P-EL's own printout of synthetic parts: refused while labelled, read once unlabelled."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
    import he_elp
    import test_w3c_elp_rule as t
    out = he_elp.main(parts=t.fake_parts(), synthetic=True, show=False)
    text = "\n".join(out["lines"])
    with pytest.raises(SystemExit):
        c.parse_ours(text, "2^3P")
    plain = text.replace("SYNTHETIC PARTS, NOT HELIUM: ", "")
    got = c.parse_ours(plain, "2^3P")
    assert sorted(got) == sorted([(t_, "2^3P") for t_ in c.TERMS] + [c.TRANSITION])
    # gA fails on synthetic parts, so no part is valid and neither are the total and the transition
    assert not any(ok for _, _, ok in got.values())
    passing = plain.replace("False (he_el", "True (he_el").replace("-> FAIL", "-> pass").replace(
        "all guards do NOT all pass: the value is exploratory", "all guards pass")
    got = c.parse_ours(passing, "2^3P")
    assert all(ok for _, _, ok in got.values())
    assert got[("E_L", "2^3P")][0] == Decimal(he_elp.mp.nstr(out["E_L"], 9))


def test_every_reference_row_is_in_both_transcriptions_once():
    """Counts only: each location the script reads exists once in S3's file and has one S4 match."""
    n = 0
    for key in ("PYP21", "YPP18"):
        for t, s in c.QUANTITIES[:-1]:
            loc = c.ref_location(key, t, s)
            if loc is None:
                continue
            assert c.ref_counts(key, loc) == (1, 1), (key, t, s)
            n += 1
    assert n == 14
    assert c.ref_location("YPP18", "E_L", "2^3S") is None


def test_references_read_through_compare_he_booleans_only():
    """W3c run 137: the 14 rows, and PYP21's transition, through compare_he.references, the comparing run's own path:
    both transcriptions agree exactly, the value is a finite decimal and u(ref) > 0. Only names and reasons are put in a
    failure message; no value, uncertainty or printed string is."""
    found = {}
    for key in ("PYP21", "YPP18"):
        refs, missing = c.references(key)
        bad = [f"{key} {q}: {why}" for q, why in missing.items()]
        for q, entry in refs.items():
            v, u = entry[0], entry[1]
            ok = isinstance(v, Decimal) and isinstance(u, Decimal) and v.is_finite() and u.is_finite() and u > 0
            if not ok:
                bad.append(f"{key} {q}: not a finite decimal with u > 0")
        assert not bad, "; ".join(bad)
        found[key] = sorted(refs)
    assert len(found["PYP21"]) == 9 and len(found["YPP18"]) == 6
    assert c.TRANSITION in found["PYP21"] and c.TRANSITION not in found["YPP18"]


def test_main_refuses_before_2P_exists(capsys):
    if os.path.exists(os.path.join(HERE, c.OURS["2^3P"])):
        pytest.skip("rule HE2P-EL's printout exists: the comparison may run")
    assert c.main() == 1
    assert "nothing compared, no reference value read" in capsys.readouterr().out


def test_lead_quotes_are_checked_against_their_rows(tmp_path):
    f = tmp_path / "claims.md"
    f.write_text("| ID | Claim | Evidence | Status | Runs | Checked by | Date |\n"
                 "| P-998 | E_L(2³S) = −804.35 ± 0.12 (alpha^7 m), |x| bars | e | derived | r | — | d |\n"
                 "| P-999 | twice: 1.0 ± 0.1 and 1.0 ± 0.1 | e | derived | r | — | d |\n", encoding="utf-8")
    got = c.lead(str(f), {("E_L", "2^3S"): ("P-998", "−804.35 ± 0.12")})
    assert got[("E_L", "2^3S")][:2] == (Decimal("-804.35"), Decimal("0.12"))
    with pytest.raises(SystemExit):
        c.lead(str(f), {("E_L", "2^3S"): ("P-999", "1.0 ± 0.1")})
    with pytest.raises(SystemExit):
        c.lead(str(f), {("E_L", "2^3S"): ("P-997", "1.0 ± 0.1")})
    with pytest.raises(SystemExit):
        c.lead(str(f), {("E_L", "2^3S"): ("P-998", "−804.36 ± 0.12")})


def test_table_counts_valid_values_only():
    mine = {("E_L1", "2^3S"): (Decimal("1.0"), Decimal("0.1"), True),
            ("E_L2", "2^3S"): (Decimal("1.0"), Decimal("0.1"), False),
            ("E_L3", "2^3S"): (Decimal("2.0"), Decimal("0.1"), True)}
    theirs = {("E_L1", "2^3S"): (Decimal("1.05"), Decimal("0.01"), "x"),
              ("E_L2", "2^3S"): (Decimal("5"), Decimal("0.01"), "x"),
              ("E_L3", "2^3S"): (Decimal("1.0"), Decimal("0.01"), "x")}
    lines, counts = c.table(mine, theirs, "synthetic")
    assert counts == {"agree": 1, "disagree": 1}
    assert any("not counted" in line for line in lines)
