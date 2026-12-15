"""N5: the exact checks of the printed retarded electron-ion kernel (arXiv:1007.1440v1)."""
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "helium" / "approaches" / "n5_check_printed_kernel.py"


def test_printed_kernel_checks():
    out = subprocess.run([sys.executable, str(SCRIPT)], capture_output=True, text=True,
                         check=True, timeout=900).stdout
    # Mellin moments and the Kelsey-Spruch far zone 11/(4 pi)
    assert "ALL AGREE" in out
    assert "M(5) = 11/4" in out
    assert "-> Kelsey-Spruch 11/(4 pi): agree" in out
    # the printed beta(k) (E^2 + E_k^2) does not reproduce F(k); E^2 - E_k^2 does
    lines = [l for l in out.splitlines() if "alpha_d at real E_k" in l]
    assert any("as printed" in l and "= 0" not in l for l in lines)
    assert any("E^2 - E_k^2" in l and l.rstrip().endswith("= 0") for l in lines)


def test_output_file_matches_script():
    out = subprocess.run([sys.executable, str(SCRIPT)], capture_output=True, text=True,
                         check=True, timeout=900).stdout
    saved = (SCRIPT.parent / "n5_check_printed_kernel_output.txt").read_text()
    assert out == saved
