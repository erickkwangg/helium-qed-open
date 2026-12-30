"""Tests of helium/w5/w5a_noise_table.py (W5 run 26): the noise-growth table read from committed rows."""

import importlib.util
import json
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"


def load_module():
    spec = importlib.util.spec_from_file_location("w5a_noise_table", W5 / "w5a_noise_table.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_rerun_reproduces_committed_files(tmp_path, monkeypatch):
    mod = load_module()
    monkeypatch.setattr(mod, "OUT_JSON", tmp_path / "t.json")
    monkeypatch.setattr(mod, "OUT_TXT", tmp_path / "t.txt")
    mod.main()
    assert (tmp_path / "t.json").read_text() == (W5 / "w5a_noise_table.json").read_text()
    assert (tmp_path / "t.txt").read_text() == (W5 / "w5a_noise_table_output.txt").read_text()


def test_noise_values_are_the_rows_own():
    """Each tabulated noise term is the largest of the three draws stored in its row file."""
    table = json.loads((W5 / "w5a_noise_table.json").read_text())["noise"]
    for name, t in table.items():
        rows_dir = ROOT / t["rows_dir"]
        for omega, r in t["by_omega"].items():
            hits = []
            for path in rows_dir.glob("*.json"):
                data = json.loads(path.read_text())
                for row in data["rows"] if "rows" in data else [data]:
                    if (row["omega"] == int(omega) and row["quadrature_n"] == 8 and row["chunk"] == r["chunk"]):
                        hits.append(max(row["noise_changes"]))
            assert hits == [r["noise"]], (name, omega)


def test_sp3_value_row_noise_and_growth():
    """The 2^3P U_p form's noise term at Omega 10 is rule SP3's (sp3_value.json), and it grows with Omega."""
    out = json.loads((W5 / "w5a_noise_table.json").read_text())
    sp = out["noise"]["SP2/SP3"]["by_omega"]
    sp3 = json.loads((W5 / "sp3_value.json").read_text())
    assert f"{sp['10']['noise']:.2e}" == sp3["u_parts"]["noise"]
    assert sp["10"]["noise"] > 50 * sp["8"]["noise"]
    p1 = out["noise"]["SP1"]["by_omega"]
    assert p1["6"]["noise"] < p1["8"]["noise"] < p1["10"]["noise"]
    # the projection is a judgment and is labelled so
    assert "judgment" in out["label"]
    lo, hi = out["projection_judgment"]["omega12_double_eps1e-13"]
    assert lo < hi and lo > float(sp3["u"]), "the projected Omega-12 noise alone exceeds SP3's whole u"


def test_spin_rows_budget_matches_value_files():
    out = json.loads((W5 / "w5a_noise_table.json").read_text())["spin_rows"]
    for rule, fname in (("PS1", "ps1_value.json"), ("PS2", "ps2_value.json")):
        data = json.loads((W5 / fname).read_text())
        for row, r in data["rows"].items():
            if r.get("u") is None:
                continue
            got = out[f"{rule} {row}"]
            assert got["u"] == r["u"] and got["value"] == r["value"]
            assert got["largest_part"] in ("power_tail", "one_over_omega_tail", "twice_step")
