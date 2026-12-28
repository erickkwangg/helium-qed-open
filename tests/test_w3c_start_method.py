"""W3c run 143: helium/checks/w3c/start_method.py, the Spark's pre-flight commands under another CPython with every
process pool's start method recorded (NOTES.md section 162). These tests run only made-up scripts, never a dry run."""
import os
import sys

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, os.path.abspath(HERE))

import print_entry  # noqa: E402
import start_method as S  # noqa: E402

TINY = '''
import concurrent.futures
import multiprocessing as mpc
import multiprocessing.pool


def default_pool():
    with mpc.Pool(2) as p:
        return p.map(abs, [-1, -2])


def fork_pool():
    with mpc.get_context("fork").Pool(1) as p:
        return p.map(abs, [-3])


def thread_pool():
    with multiprocessing.pool.ThreadPool(2) as p:
        return p.map(abs, [-4])


def default_process():
    p = mpc.Process(target=abs, args=(-5,))
    p.start()
    p.join()
    return p.exitcode


def executor():
    with concurrent.futures.ProcessPoolExecutor(1) as ex:
        return ex.submit(abs, -6).result()


if __name__ == "__main__":
    print(default_pool(), fork_pool(), thread_pool(), default_process(), executor())
    print("ran: True")
'''


def test_passes_reads_the_last_line_as_the_do_lines_do():
    assert S.passes("seconds in all: 52.6\nall equal: True\n", "precheck")
    assert not S.passes("all equal: True\nseconds in all: 52.6\n", "precheck")
    assert not S.passes("all equal: False\n", "precheck")
    assert S.passes("a: False\nevery job ran: True\n\n", "dryrun")
    assert not S.passes("sum C4: True\nall 25 commands ran and every sum composed: True (281 s in all)\n", "dryrun")
    assert not S.passes("", "dryrun") and not S.passes("\n\n", "precheck")


def test_the_steps_are_the_do_lines_commands():
    """Each step is the command its Spark task's Do line gives, with the same arguments."""
    task = {"spark_precheck": "W3c4", "w3c4_dryrun": "W3c4", "w3c2_dryrun": "W3c2", "w3c3_precheck": "W3c3",
            "w3c3_dryrun": "W3c3"}
    assert [s[0] for s in S.STEPS] == list(task)
    for name, args, kind in S.STEPS:
        do = [ln for ln in print_entry.entry(task[name]) if ln.startswith("- Do:")]
        assert len(do) == 1
        assert f"OMP_NUM_THREADS=1 python helium/checks/w3c/{' '.join(args)} > " in do[0]
        assert kind == ("precheck" if name.endswith("precheck") else "dryrun")


def test_hook_env_puts_the_hook_first_and_leaves_os_environ(tmp_path):
    base = {"PYTHONPATH": "/x", "W3C_SM_FORCE": "spawn", "OMP_NUM_THREADS": "4"}
    env = S.hook_env(str(tmp_path), "/tmp/log", base=base)
    assert env["PYTHONPATH"] == str(tmp_path / "hook") + os.pathsep + "/x"
    assert "W3C_SM_FORCE" not in env and env["OMP_NUM_THREADS"] == "1" and env["W3C_SM_LOG"] == "/tmp/log"
    assert base == {"PYTHONPATH": "/x", "W3C_SM_FORCE": "spawn", "OMP_NUM_THREADS": "4"}
    assert S.hook_env(str(tmp_path), "/tmp/log", "forkserver", base={})["W3C_SM_FORCE"] == "forkserver"
    assert (tmp_path / "hook" / "sitecustomize.py").read_text() == S.HOOK


def test_the_hook_records_each_pools_start_method_and_its_maker(tmp_path):
    """In a new process with forkserver as the default (as CPython 3.14's on Linux): the default context's pool, process
    and executor take forkserver, the fork context's pool fork; a thread pool is not recorded. Then the same script
    with this interpreter's own default."""
    script = tmp_path / "tiny.py"
    script.write_text(TINY)
    os.makedirs(tmp_path / "a")
    r = S.run_step(sys.executable, "tiny", [str(script)], "dryrun", str(tmp_path / "a"), "forkserver")
    assert r["exit"] == 0 and r["passes"] and r["error"] == ""
    got = sorted((x["kind"], x["method"], x["file"], x["function"]) for x in r["records"])
    assert got == [("Pool", "fork", "tiny.py", "fork_pool"), ("Pool", "forkserver", "tiny.py", "default_pool"),
                   ("Process", "forkserver", "tiny.py", "default_process"),
                   ("ProcessPoolExecutor", "forkserver", "tiny.py", "executor")]
    line = S.describe("tiny", r)
    assert "not fork: ['tiny.py:default_pool (Pool, forkserver)', 'tiny.py:default_process (Process, forkserver)'" \
        in line and "last line passes its Do line's test: True" in line
    os.makedirs(tmp_path / "b")
    own = S.interpreter(sys.executable)[1]
    r = S.run_step(sys.executable, "tiny", [str(script)], "dryrun", str(tmp_path / "b"))
    assert r["exit"] == 0 and {x["method"] for x in r["records"]} == ({"fork"} if own == "fork" else {"fork", own})


def test_a_failing_command_reports_its_last_error_line(tmp_path):
    script = tmp_path / "bad.py"
    script.write_text("print('all equal: True')\nraise ValueError('made up')\n")
    r = S.run_step(sys.executable, "bad", [str(script)], "precheck", str(tmp_path))
    assert r["exit"] == 1 and r["passes"] and r["records"] == []
    assert r["error"] == "ValueError: made up"
    assert S.describe("bad", r).endswith("pools and processes: none; not fork: none; error: ValueError: made up")
