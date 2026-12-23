"""W3c run 13: how sparse the r^0 functions may be, in the one-electron model (helium/checks/w3c/hyd_r0_sparse.py,
NOTES.md section 21). Reads the committed output (the run takes one to two minutes); no helium number."""
import os

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")


def _rows():
    text = open(os.path.join(HERE, "hyd_r0_sparse_output.txt"), encoding="utf-8").read()
    rows = {}
    for ln in text.splitlines():
        parts = ln.split()
        if parts and parts[0] in ("coarse", "half"):
            name = " ".join(parts[1:len(parts) - 9])
            rows[(parts[0], name)] = [float(v) for v in parts[-6:]]
    return rows


def test_all_rows_present():
    rows = _rows()
    assert len(rows) == 12
    assert ("coarse", "x2 to K/256") in rows and ("half", "two + top") in rows


def test_sparse_ladders_reaching_the_top_hold_on_the_coarse_ladder():
    rows = _rows()
    for name in ("x2", "x4", "x8"):
        assert max(abs(v) for v in rows[("coarse", name)]) < 4e-9, name


def test_ladders_stopped_early_fail_beyond_about_zeta_top_squared_over_two():
    rows = _rows()
    to192, to12 = rows[("coarse", "x2 to K/16")], rows[("coarse", "x2 to K/256")]
    assert max(abs(v) for v in to192[:4]) < 1e-11 and abs(to192[5]) > 1e-9      # fine to 1e4, not at 1e6
    assert max(abs(v) for v in to12[:2]) < 1e-10 and abs(to12[5]) > 1e-7         # fine to 1e2, not at 1e6
    assert 1e-8 < abs(rows[("coarse", "two + top")][5]) < 1e-7                    # one top function: between


def test_half_ladder_rows_all_small():
    rows = _rows()
    for (lad, name), vals in rows.items():
        if lad == "half":
            assert max(abs(v) for v in vals) < 5e-16, name
