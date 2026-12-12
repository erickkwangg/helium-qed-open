"""Internal consistency of the S4 checker transcription (reference_values_check.yaml).

These sums use only the checker's file: printed totals must equal the sum of the
printed parts within last-digit rounding (at most 2 units of 0.001 for these tables).
"""
import json
from decimal import Decimal as D
from pathlib import Path

CHECK = Path(__file__).resolve().parents[1] / "helium/targets/reference_values_check.yaml"
E = json.loads(CHECK.read_text())["entries"]


def g(src, lab, row, col):
    hits = [e for e in E if (e["source"], e["label"], e["row"], e["column"]) == (src, lab, row, col)]
    assert len(hits) == 1, (src, lab, row, col)
    return D(hits[0]["value"])


def test_keys_unique():
    keys = [(e["source"], e["label"], e["row"], e["column"]) for e in E]
    assert len(keys) == len(set(keys))


def test_pyp21_table5_terms_add_to_total():
    terms = ["$E_L^{(7)}$", "$E^{(7)}_{\\rm SE}$", "$E^{(7)}_{\\rm VP}$",
             "$E^{(7)}_{\\rm rad2}$", "$E^{(7)}_{\\rm rad3}$", "$E^{(7)}_{\\rm exch}$"]
    for st in ("2^3S", "2^3P", "He+(1S)"):
        s = sum(g("PYP21", "tab:ma7", t, st) for t in terms)
        assert abs(s - g("PYP21", "tab:ma7", "$E^{(7)}$", st)) <= D("0.002")
    assert g("PYP21", "tab:ma7", "$E^{(7)}$", "2^3S") == D("-1302.348")


def test_pyp21_table6_rows_and_total():
    for st in ("2^3S", "2^3P"):
        tot = 0
        for o in ["\\alpha^2", "\\alpha^4", "\\alpha^5", "\\alpha^6", "\\alpha^7", "\\alpha^8", "NS", "NP"]:
            row = f"{st} {o}"
            parts = sum(D(e["value"]) for e in E
                        if e["label"] == "tab:5" and e["row"] == row and e["column"] != "Sum")
            s = g("PYP21", "tab:5", row, "Sum")
            assert abs(parts - s) <= D("0.002"), row
            tot += s
        assert tot == g("PYP21", "tab:5", f"{st} Total", "Sum")


def test_ypp18_and_pyp21_bethe_log_agree():
    for t in ("$E_{L1}$", "$E_{L2}$", "$E_{L3}$"):
        for st in ("2^3S", "2^3P"):
            assert g("YPP18", "tab:1", t, st) == g("PYP21", "tab:1", t, st)


def test_ypp22b_beta_parts_add_up():
    for st, lab in (("2^3S", "tab:S"), ("2^3P", "tab:P")):
        for z in range(2, 13):
            row = f"{st} Z={z}"
            s = sum(g("YPP22b", lab, row, c) for c in ("beta_L1", "beta_L2", "beta_L3"))
            assert abs(s - g("YPP22b", lab, row, "beta_L")) <= D("0.00003"), row


def test_lead_and_checker_transcriptions_agree(capsys):
    import importlib.util
    p = Path(__file__).resolve().parents[1] / "helium/targets/compare_transcriptions.py"
    spec = importlib.util.spec_from_file_location("compare_transcriptions", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert mod.main() == 0
    assert "matched and compared: 322" in capsys.readouterr().out
