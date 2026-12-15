"""Task RV4 (review, exploratory): slow regression tests.

Each script is run in a temporary copy of reviews/RV4 (so the committed outputs are not touched) and
its fresh output is compared with the committed one.  rv4_saturation.py (the finite-power tables,
10 to 40 minutes), rv4_recheck_convergence.py (5 minutes) and the full rv4_recheck_dm.py (8 minutes)
are not re-run; rv4_lu16.py is re-run on the committed tables, and one case of the master-equation
check is recomputed.
"""

import json
import pathlib
import re
import shutil
import subprocess
import sys

import pytest

pytestmark = pytest.mark.slow

ROOT = pathlib.Path(__file__).resolve().parents[1]
DIR = ROOT / "reviews" / "RV4"


@pytest.fixture(scope="module")
def sandbox(tmp_path_factory):
    base = tmp_path_factory.mktemp("rv4")
    d4 = base / "reviews" / "RV4"
    d3 = base / "reviews" / "RV3"
    d4.mkdir(parents=True)
    d3.mkdir(parents=True)
    for f in DIR.iterdir():
        if f.suffix in (".py", ".json"):
            shutil.copy(f, d4 / f.name)
    for name in ("rv4_saturation_output.txt", "rv4_saturation_kappa2_output.txt"):   # rv4_lu16.py reads their scaling check
        shutil.copy(DIR / name, d4 / name)
    for name in ("rv3_inputs_blind.json", "rv3_anchors.json"):
        shutil.copy(ROOT / "reviews" / "RV3" / name, d3 / name)
    return d4


def _run(sandbox, script):
    subprocess.run([sys.executable, str(sandbox / script)], cwd=sandbox.parents[1], check=True, capture_output=True, text=True)


def _numbers(text):
    return [float(x) for x in re.findall(r"[-+]?\d+\.\d+(?:[eE][-+]?\d+)?", text)]


def _same_text_up_to_rounding(new, old, tol=2e-4):
    """Same words; numbers equal to a relative or absolute tolerance (last digits depend on the machine)."""
    strip = lambda s: re.sub(r"[-+]?\d+\.\d+(?:[eE][-+]?\d+)?", "#", s)      # noqa: E731
    assert strip(new) == strip(old)
    for a, b in zip(_numbers(new), _numbers(old)):
        if abs(b) < 1e-6 and abs(a) < 1e-6:          # residuals near zero (symmetry checks) are not compared digit by digit
            continue
        assert abs(a - b) <= tol * max(1.0, abs(b)), (a, b)


def test_fourth_order_derivation_reproduces(sandbox):
    _run(sandbox, "rv4_perturbative.py")
    assert (sandbox / "rv4_perturbative_output.txt").read_text() == (DIR / "rv4_perturbative_output.txt").read_text()
    j = json.loads((sandbox / "rv4_perturbative.json").read_text())
    assert j["three_lorentzian_identity"] is True
    assert j["grating_contribution_after_velocity_integral"] == "0"


def test_checks_reproduce(sandbox):
    _run(sandbox, "rv4_checks.py")
    _same_text_up_to_rounding((sandbox / "rv4_checks_output.txt").read_text(), (DIR / "rv4_checks_output.txt").read_text())


def test_recheck_reproduces(sandbox):
    _run(sandbox, "rv4_recheck.py")
    _same_text_up_to_rounding((sandbox / "rv4_recheck_output.txt").read_text(), (DIR / "rv4_recheck_output.txt").read_text())


def test_lu16_model_and_table_reproduce(sandbox):
    """rv4_lu16.py on the committed finite-power tables and the committed rv4_recheck.json, then the 3D table."""
    shutil.copy(DIR / "rv4_recheck.json", sandbox / "rv4_recheck.json")
    _run(sandbox, "rv4_lu16.py")
    new = json.loads((sandbox / "rv4_lu16.json").read_text())["b_kHz"]
    old = json.loads((DIR / "rv4_lu16.json").read_text())["b_kHz"]
    for k in old:
        assert abs(new[k] - old[k]) < 0.05, k
    _run(sandbox, "rv4_3d_table.py")
    _same_text_up_to_rounding((sandbox / "rv4_3d_table_output.txt").read_text(), (DIR / "rv4_3d_table_output.txt").read_text(), tol=1e-3)


def test_power_recheck_reproduces(sandbox):
    _run(sandbox, "rv4_recheck_power.py")
    new = json.loads((sandbox / "rv4_recheck_power.json").read_text())
    old = json.loads((DIR / "rv4_recheck_power.json").read_text())
    assert abs(new["factor_range"][0] - old["factor_range"][0]) < 1e-4
    assert abs(new["factor_range"][1] - old["factor_range"][1]) < 1e-4


def test_sampling_check_reproduces(sandbox):
    _run(sandbox, "rv4_recheck_sampling.py")
    _same_text_up_to_rounding((sandbox / "rv4_recheck_sampling_output.txt").read_text(), (DIR / "rv4_recheck_sampling_output.txt").read_text(), tol=2e-3)


def test_master_equation_case_1_reproduces():
    """Three detunings of case 1 of rv4_recheck_dm.py, recomputed, against the committed rows."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("rv4_recheck_dm", DIR / "rv4_recheck_dm.py")
    dm = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(dm)
    com = json.loads((DIR / "rv4_recheck_dm.json").read_text())["resolved"]
    pr = com["params"]
    lad = dm.Ladder(pr["N"], pr["Ga"], pr["Gb"], pr["gphi"], pr["beta_gb"])
    for row in com["rows"][2:7:2]:
        x = dm.cross_term(lad, row["D"], pr["delta"], pr["M"], pr["g"])
        assert abs(x / row["master"] - 1) < 1e-6
        assert abs(x / row["formula"] - 1) < 5e-4


def test_crossed_polarizations_reproduce():
    """Case 2 of rv4_recheck_crossed.py (three detunings), recomputed, against the committed rows."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("rv4_recheck_crossed", DIR / "rv4_recheck_crossed.py")
    cr = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cr)
    com = json.loads((DIR / "rv4_recheck_crossed.json").read_text())["with_zx_decay"]
    pr = com["params"]
    lad = cr.VLadder(pr["N"], pr["Ga"], pr["Gb"], pr["gphi"], pr["beta_gb"], pr["gzx"])
    for row in com["rows"]:
        x = cr.cross_term(lad, row["D"], pr["delta"], pr["M"], pr["g"])
        assert abs(x - row["master"]) < 1e-6 * com["peak"]
        assert abs(x - row["hole_and_return"]) < 5e-4 * com["peak"]
