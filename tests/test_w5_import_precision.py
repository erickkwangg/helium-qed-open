"""Tests of the import-time precision scan (helium/w5/import_precision_scan.py, W5 run 93; NOTES 102).
Fast: the static part on a made-up file (what runs at import and what does not; the context against the module
object); the dynamic part on made-up modules (sinks in globals, containers, defaults, class attributes and flint;
numbers that are exact or made at a fixed precision are not sinks; a module that sets the precision is a source);
the committed record against its own text and the findings NOTES 102c states; with git history, against its
commit and the files at that commit (skipped in a shallow clone, as in CI)."""

import json
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import import_precision_scan as S  # noqa: E402

OUT_JSON = W5 / "import_precision_scan.json"
OUT_TXT = W5 / "import_precision_scan_output.txt"


def _write(tmp_path, name, text):
    p = tmp_path / name
    p.write_text(textwrap.dedent(text).lstrip("\n"))
    return p


def test_static_part_finds_what_runs_at_import(tmp_path):
    p = _write(tmp_path, "m.py", '''
        import mpmath as mp
        from mpmath import mp as ctx
        import flint
        mp.mp.dps = 40
        mp.dps = 50
        ctx.prec = 100
        flint.ctx.prec = 200
        def f():
            mp.mp.dps = 60
        if __name__ == "__main__":
            mp.mp.dps = 70
        else:
            mp.mp.dps = 71
        class C:
            mp.mp.dps = 80
            def g(self):
                mp.mp.dps = 81
        with mp.workdps(30):
            X = 1
        try:
            mp.mp.prec = 90
        except Exception:
            pass
        g = lambda: None
        if True:
            mp.mp.dps += 1
    ''')
    found, failed = S.static_sources([p], tmp_path)
    assert failed == []
    got = [(s["line"], s["kind"]) for s in found]
    ctx_kind, mod_kind = "sets the context", "sets an attribute of the module object (no effect on the context)"
    assert got == [(4, ctx_kind), (5, mod_kind), (6, ctx_kind), (7, ctx_kind), (13, ctx_kind), (15, ctx_kind),
                   (21, ctx_kind), (26, ctx_kind)]
    assert all(s["file"] == "m.py" for s in found)


def test_static_part_reports_a_file_it_cannot_parse(tmp_path):
    p = _write(tmp_path, "bad.py", "def (:\n")
    found, failed = S.static_sources([p], tmp_path)
    assert found == [] and len(failed) == 1 and failed[0]["file"] == "bad.py"


def test_dynamic_part_finds_sinks_and_not_fixed_numbers(tmp_path):
    _write(tmp_path, "m.py", '''
        import mpmath as mp
        import flint
        TOL = mp.mpf("1e-12")
        TWO = mp.mpf(2)
        HALF = mp.mpf("0.5")
        THIRD = [mp.mpf(1) / 3]
        TABLE = {"a": {"b": (mp.mpf("0.1"), 7)}}
        with mp.workprec(53):
            FIXED = mp.mpf("-2.133")
        def f(x, t=mp.mpf("0.3"), *, k=mp.mpf("0.7")):
            return x
        class K:
            c = mp.mpf("0.9")
            d = mp.mpf(3)
            def g(self, y=mp.mpf(5)):
                return y
        A = flint.arb(1) / 3
        Q = flint.fmpq(1, 3)
        P = mp.pi
    ''')
    rec = S.scan_file(tmp_path, "m.py")
    assert rec["status_53"] == rec["status_high"] == "ok" and rec["error"] is None
    names = {s["name"] for s in rec["sinks"]}
    assert names == {"TOL", "THIRD[0]", "TABLE['a']['b'][0]", "f.__defaults__[0]", "f.__kwdefaults__['k']",
                     "K.c", "A"}
    assert rec["source"] is None
    tol = next(s for s in rec["sinks"] if s["name"] == "TOL")
    assert tol["at_53_bits"] != tol["at_50_digits"]
    # TWO, HALF, FIXED, K.d and g's default are numbers too, the same at both precisions
    assert rec["n_values"] == 12


def test_dynamic_part_finds_a_source(tmp_path):
    _write(tmp_path, "m.py", '''
        import mpmath as mp
        mp.mp.dps = 40
        X = mp.mpf("0.1")
    ''')
    rec = S.scan_file(tmp_path, "m.py")
    assert rec["sinks"] == []          # X is parsed at the module's own 40 digits in both imports
    assert rec["source"] == [{"before": [53, 53], "after": [136, 53]},
                             {"before": [169, 169], "after": [136, 169]}]


def test_dynamic_part_reports_a_failed_import(tmp_path):
    _write(tmp_path, "m.py", "raise RuntimeError('no')\n")
    rec = S.scan_file(tmp_path, "m.py")
    assert rec["status_53"] == rec["status_high"] == "import failed"
    assert "RuntimeError: no" in rec["error"] and rec["sinks"] == []


def test_committed_record_is_its_text_and_as_recorded():
    rec = json.loads(OUT_JSON.read_text())
    assert OUT_TXT.read_text().rstrip("\n") == S.report(rec)
    assert rec["high_dps"] == 50 and rec["path_dirs"] == list(S.PATH_DIRS)
    assert rec["static_unparsed"] == [] and rec["worktree_status_after_scan"] == []
    assert len(rec["static_sources"]) == 91
    assert sum(s["file"].startswith("helium/w5/") for s in rec["static_sources"]) == 25
    assert all(s["kind"] == "sets the context" for s in rec["static_sources"])
    dyn = rec["dynamic"]
    assert len(dyn) == rec["dynamic_files"] == 327
    assert all(r["status_53"] == r["status_high"] == "ok" for r in dyn)
    sinks = {(r["file"], s["name"]) for r in dyn for s in r["sinks"]}
    assert sinks == {("helium/w5/d7_hydrogen_ops.py", "numeric_check.__defaults__[1]"),
                     ("helium/w5/d10_r2_hydrogen.py", "check_w_rules.__defaults__[0]")}
    assert sum(1 for r in dyn if r["source"]) == 47
    # the two sinks are the check cutoffs the record names: 1e-25 and 1e-12, each printed to 2 or 3 digits
    d7 = (W5 / "d7_hydrogen_ops.py").read_text()
    d10 = (W5 / "d10_r2_hydrogen.py").read_text()
    assert 'def numeric_check(n, Zval=2, a=mp.mpf("1e-25")):' in d7 and '{"1/r^3": f"{e3:.1e}"' in d7
    assert 'def check_w_rules(mu_num=mp.mpf("1e-12")):' in d10 and "{worst:.2e}" in d10


def test_committed_record_covers_the_files_at_its_commit():
    rec = json.loads(OUT_JSON.read_text())
    commit = rec["commit"]
    if subprocess.run(["git", "cat-file", "-e", commit + "^{commit}"], cwd=ROOT, capture_output=True).returncode:
        pytest.skip("the record's commit is not in this clone (a shallow checkout, as in CI)")
    assert subprocess.run(["git", "merge-base", "--is-ancestor", commit, "HEAD"], cwd=ROOT).returncode == 0
    names = subprocess.run(["git", "ls-tree", "-r", "--name-only", commit], cwd=ROOT, capture_output=True,
                           text=True, check=True).stdout.splitlines()
    want = sorted(n for n in names if n.startswith("helium/w5/") and n.count("/") == 2 and n.endswith(".py")
                  and n != "helium/w5/import_precision_scan.py")
    want += sorted(n for n in names if n.startswith("tests/test_w5_") and n.endswith(".py")
                   and n != "tests/test_w5_import_precision.py")
    assert [r["file"] for r in rec["dynamic"]] == want
    parsed = [n for n in names if (n.startswith("helium/") or n.startswith("tests/")) and n.endswith(".py")]
    assert rec["static_files_parsed"] == len(parsed)
