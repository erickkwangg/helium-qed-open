"""W3c run 142: rule HE2P-EL's gA across kinds of runner (helium/checks/w3c/cpu_dispatch.py, NOTES.md section 161).

The script's pieces, without the chain: the printout comparison on made-up text (he_elp.lines_in's test, both ways),
the two settings' environments (B's variables set, A's removed even if the caller had set them), the probe in a fresh
process under each setting, a step that fails in its new process reported with its error, and mode `calls`'s watcher
(sys.monitoring) on a small example with a forked child. The chain itself (about 20 minutes) is the script's run, whose
printouts are cpu_dispatch_output.txt and cpu_dispatch_calls_output.txt. A few seconds.
"""
import os
import sys

import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import cpu_dispatch as cdp  # noqa: E402
import he_elp  # noqa: E402


def test_compare_counts_lines_both_ways_as_lines_in_does():
    a = "x 1\n\n  y 2\nz 3\n"
    same = cdp.compare(a, a)
    assert same == {"identical": True, "lines A": 3, "lines B": 3, "B's not in A": 0, "A's not in B": 0}
    b = "x 1\n  y 7\nz 3\n"
    d = cdp.compare(a, b)
    assert not d["identical"] and d["B's not in A"] == 1 and d["A's not in B"] == 1
    assert he_elp.lines_in(b, a) is False and he_elp.lines_in(a, a) is True
    # a line of B that is a substring of A's text counts as found, as in he_elp.lines_in
    assert cdp.compare("abc def\n", "abc\n")["B's not in A"] == 0 == int(not he_elp.lines_in("abc\n", "abc def\n"))
    # a blank-only difference is not a line
    assert cdp.compare("a\n", "a\n\n   \n")["B's not in A"] == 0


def test_settings_environment(monkeypatch):
    seen = {}

    class FakePopen:
        def __init__(self, argv, env, **kw):
            seen[argv[-1]] = {k: env.get(k) for k in cdp.B_ENV}

    monkeypatch.setattr(cdp.subprocess, "Popen", FakePopen)
    monkeypatch.setenv("NPY_DISABLE_CPU_FEATURES", "SOMETHING")
    cdp.start("probe", ["A-run"], "A")
    cdp.start("probe", ["B-run"], "B")
    assert seen["A-run"] == {k: None for k in cdp.B_ENV}
    assert seen["B-run"] == cdp.B_ENV
    assert set(cdp.SETTINGS) == {"A", "B"} and cdp.SETTINGS["A"] == {}
    assert "X86_V4" in cdp.B_ENV["NPY_DISABLE_CPU_FEATURES"].split() and cdp.B_ENV["OPENBLAS_CORETYPE"] == "Zen"


def test_probe_in_fresh_processes_under_each_setting():
    pr = cdp.both("probe", lambda s: [])
    for s in cdp.SETTINGS:
        assert pr[s]["probe"]["numpy"] is True and isinstance(pr[s]["probe"]["targets"], list)
    a, b = pr["A"]["probe"], pr["B"]["probe"]
    assert "X86_V4" not in b["targets"] and "AVX512_ICL" not in b["targets"]
    if "X86_V4" in a["targets"]:            # an AVX512 machine: the settings take different paths
        assert a != b
    assert cdp.describe({"numpy": False}) == "numpy not imported"
    assert cdp.describe(b).startswith("numpy targets ")


def test_a_failing_step_is_reported_with_its_error():
    p = cdp.start("no-such-step", [], "A")
    r = cdp.finish(p)
    assert "error" in r and r["error"].startswith("exit 1:") and "no-such-step" in r["error"]


@pytest.mark.parametrize("text", ["", "\n\n"])
def test_compare_on_empty_printouts(text):
    c = cdp.compare(text, text)
    assert c["identical"] and c["lines A"] == 0 == c["B's not in A"]


def test_watch_records_numpy_code_and_code_that_refers_to_it_also_in_a_forked_child(tmp_path):
    """Mode `calls`'s watcher, in a new process (sys.monitoring's tool IDs are per process): a function that refers to
    numpy and numpy's own Python functions are recorded once each, a function that does not refer to numpy is not, and
    a child forked after watch() records into its own file."""
    import subprocess
    if not hasattr(sys, "monitoring"):
        pytest.skip("sys.monitoring needs CPython 3.12 or later")
    log = str(tmp_path / "seen")
    code = (f"import os, sys; sys.path.insert(0, {HERE!r})\n"
            "import numpy as np\nimport cpu_dispatch as c\n"
            f"c.watch({log!r})\n"
            "def uses(x):\n    return np.exp(x) + np.linalg.norm([x, x])\n"
            "def plain(x):\n    return x + 1\n"
            "uses(1.0); uses(2.0); plain(3)\n"
            "pid = os.fork()\n"
            "if pid == 0:\n"
            "    def child():\n        return np.sum([1, 2])\n"
            "    child(); os._exit(0)\n"
            "os.waitpid(pid, 0)\n")
    subprocess.run([sys.executable, "-c", code], check=True, cwd=str(tmp_path))
    got = cdp.seen(log)
    names = {q for _, _, q in got}
    assert ("refers", "<string>", "uses") in got and ("refers", "<string>", "child") in got
    assert "plain" not in names
    assert ("numpy", "_linalg.py", "norm") in got and ("numpy", "fromnumeric.py", "sum") in got
    assert len(list(tmp_path.glob("seen.*"))) == 2
    with open(next(iter(tmp_path.glob("seen.*"))), encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    assert len(lines) == len(set(lines))          # each code object once per process
