"""R3c (blind checker), run 16: the k integral of helium/checks/r3c/lk_he.py split over processes (part I of N, then combine)
gives the same file as the unsplit solve, to the last printed digit, on a tiny basis (psi = S(4), 3P-odd degree 2)."""
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
R3C = os.path.join(HERE, "..", "helium", "checks", "r3c")
sys.path.insert(0, R3C)
sys.path.insert(0, os.path.join(HERE, "..", "helium", "wavefunctions"))

import lk_he  # noqa: E402


def test_split_equals_unsplit(tmp_path):
    os.makedirs(os.path.join(R3C, "cache"), exist_ok=True)
    if not os.path.exists(os.path.join(R3C, "cache", "2S3_single_4.json")):
        subprocess.run([sys.executable, os.path.join(R3C, "solve_states.py"), "4", "single"], check=True,
                       capture_output=True)
    lk_he.build(4, 2, "T1")
    kw = dict(K0s=(1000,), nodes=8, prec=128)
    a_dir, c_dir = tmp_path / "a", tmp_path / "c"
    a_dir.mkdir()
    c_dir.mkdir()
    lk_he.solve(4, 2, "T1", outdir=str(a_dir), **kw)
    for i in range(3):
        lk_he.solve(4, 2, "T1", part=(i, 3), **kw)
    lk_he.solve(4, 2, "T1", combine=3, outdir=str(c_dir), **kw)
    name = "lk_T1_psi4_om2_p128_n8_K1000.json"
    a = json.load(open(a_dir / name))
    c = json.load(open(c_dir / name))
    for m in ("M1", "M2", "M3", "M4"):
        assert a["K1000"][m]["lnk0"] == c["K1000"][m]["lnk0"]
    assert a["K1000"]["low"] == c["K1000"]["low"]
    assert a["p2N"] == c["p2N"] and a["max_rad_f"] == c["max_rad_f"] and a["f_samples"] == c["f_samples"]
    # a missing part is an error, not a silent gap
    os.remove(lk_he._part_path(4, 2, "T1", 128, 8, (1000,), 2, 3))
    try:
        lk_he.solve(4, 2, "T1", combine=3, outdir=str(c_dir), **kw)
        raise AssertionError("combine with a missing part must fail")
    except FileNotFoundError:
        pass
