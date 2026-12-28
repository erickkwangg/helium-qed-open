"""The DGX Spark's pre-flight commands under another CPython, with every process pool's start method recorded (W3c run
143; NOTES.md section 162).

Why. CPython 3.14 changed multiprocessing's default start method on Linux from "fork" to "forkserver" (on this
project's runners: CPython 3.13.18 says fork, 3.14.11 and 3.15.3 say forkserver). The Spark tasks W3c2, W3c3 and W3c4
ask for "CPython 3.12 or later", and their jobs build a state once and fork their workers after it, so a pool made
with the default context would, under 3.14, start workers that inherit nothing of that state (and must pickle what
they run). The jobs' own drivers name the fork context; seven modules of this folder make pools with the default
context (he_d2, he_pl2_ladder, he_pl2_steep, he_x1r1's fill_quad, hyd_el1, hyd_el2, hyd_el3), and three of them are
imported by W3c2's job script. Nothing had run any Spark command under CPython 3.13 or later (NOTES.md section 151
checked only that the pinned wheels exist).

What it runs. The five pre-flight commands of the Spark tasks' Do lines, as those lines give them, each in a new
process of the interpreter given (default: this one), from the repository root, with OMP_NUM_THREADS=1, their printouts
kept in a temporary folder: spark_precheck.py and w3c4_dryrun.py 2 (W3c4), w3c2_dryrun.py 2 (W3c2), w3c3_precheck.py
and w3c3_dryrun.py 2 (W3c3). The dry runs run every Spark job's own code on samples (never a rule row). A sitecustomize
module, written to the temporary folder (never into the repository) and put first on PYTHONPATH, records in every
process each process pool made (its class, the start method it takes, the file and function that made it), each
ProcessPoolExecutor, and each process started with the default context outside a pool. With --force METHOD it also
sets the default start method in every process (3.14's default on an older interpreter).

Printed: the interpreter's version and default start method; per command, its exit code, whether its last line passes
its Do line's test ("all equal: True" for the pre-checks; ends in True for the dry runs), its seconds, its pools by
start method, and the file and function of any pool or process whose method is not fork; for a failed command the last
line of its error output (cut). Never a line of a printout.

Run:  python helium/checks/w3c/start_method.py [--python PATH] [--force METHOD] [--only NAME,NAME]

Printouts of W3c run 143 (an AMD EPYC 7763; venvs of the runner's CPython 3.14.11 and 3.15.3 with `pip install
--only-binary=:all: -r requirements.lock`): start_method_314_output.txt and start_method_315_output.txt.
"""
import collections
import json
import os
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))

# (name, the script and its arguments as the Do lines give them, how its last line is read)
STEPS = [("spark_precheck", ["spark_precheck.py"], "precheck"),
         ("w3c4_dryrun", ["w3c4_dryrun.py", "2"], "dryrun"),
         ("w3c2_dryrun", ["w3c2_dryrun.py", "2"], "dryrun"),
         ("w3c3_precheck", ["w3c3_precheck.py"], "precheck"),
         ("w3c3_dryrun", ["w3c3_dryrun.py", "2"], "dryrun")]

HOOK = r'''
import os
import sys

_LOG = os.environ.get("W3C_SM_LOG")
if _LOG:
    import json
    import multiprocessing
    import multiprocessing.pool
    import multiprocessing.process

    if os.environ.get("W3C_SM_FORCE"):
        multiprocessing.set_start_method(os.environ["W3C_SM_FORCE"], force=True)
    _OWN = os.path.abspath(__file__)
    _LIB = (os.sep + "multiprocessing" + os.sep, os.sep + "concurrent" + os.sep + "futures" + os.sep)

    def _where():
        f = sys._getframe(1)
        while f is not None and (os.path.abspath(f.f_code.co_filename) == _OWN
                                 or any(s in f.f_code.co_filename for s in _LIB)):
            f = f.f_back
        return ("?", "?") if f is None else (os.path.basename(f.f_code.co_filename), f.f_code.co_name)

    def _log(kind, method):
        fn, func = _where()
        with open(_LOG, "a") as fh:
            fh.write(json.dumps({"pid": os.getpid(), "kind": kind, "method": method, "file": fn,
                                 "function": func}) + "\n")

    _pool_init = multiprocessing.pool.Pool.__init__

    def _init(self, processes=None, initializer=None, initargs=(), maxtasksperchild=None, context=None):
        if not isinstance(self, multiprocessing.pool.ThreadPool):
            _log(type(self).__name__, (context or multiprocessing.get_context()).get_start_method())
        return _pool_init(self, processes, initializer, initargs, maxtasksperchild, context)

    multiprocessing.pool.Pool.__init__ = _init
    _start = multiprocessing.process.BaseProcess.start

    def _pstart(self):
        if type(self) is multiprocessing.Process:          # the default context's class (a pool's workers are not)
            _log("Process", multiprocessing.get_start_method())
        return _start(self)

    multiprocessing.process.BaseProcess.start = _pstart
    import concurrent.futures.process as _cfp
    _ppe = _cfp.ProcessPoolExecutor.__init__

    def _pinit(self, max_workers=None, mp_context=None, *args, **kwargs):
        _log("ProcessPoolExecutor", (mp_context or multiprocessing.get_context()).get_start_method())
        return _ppe(self, max_workers, mp_context, *args, **kwargs)

    _cfp.ProcessPoolExecutor.__init__ = _pinit
'''


def passes(text, kind):
    """Whether a printout's last line passes its Do line's test: "all equal: True" for a pre-check, ending in True for a
    dry run."""
    lines = [ln.rstrip() for ln in text.splitlines() if ln.strip()]
    if not lines:
        return False
    return lines[-1] == "all equal: True" if kind == "precheck" else lines[-1].endswith("True")


def hook_env(folder, log, force=None, base=None):
    """The environment of a command: the hook first on PYTHONPATH, its log, the forced method if any, one thread."""
    env = dict(os.environ if base is None else base)
    hook_dir = os.path.join(folder, "hook")
    if not os.path.exists(os.path.join(hook_dir, "sitecustomize.py")):
        os.makedirs(hook_dir, exist_ok=True)
        with open(os.path.join(hook_dir, "sitecustomize.py"), "w", encoding="utf-8") as f:
            f.write(HOOK)
    env["PYTHONPATH"] = hook_dir + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    env["W3C_SM_LOG"] = log
    env.pop("W3C_SM_FORCE", None)
    if force:
        env["W3C_SM_FORCE"] = force
    env["OMP_NUM_THREADS"] = "1"
    return env


def records(log):
    if not os.path.exists(log):
        return []
    with open(log, encoding="utf-8") as f:
        return [json.loads(ln) for ln in f if ln.strip()]


def run_step(python, name, args, kind, folder, force=None):
    """One command in a new process; its printout stays in folder. Returns its exit code, test, seconds, records and
    the last line of its error output."""
    log, out = os.path.join(folder, f"{name}.log"), os.path.join(folder, f"{name}_output.txt")
    t0 = time.time()
    with open(out, "w", encoding="utf-8") as fo:
        p = subprocess.run([python, os.path.join(HERE, args[0]), *args[1:]], cwd=ROOT, stdout=fo,
                           stderr=subprocess.PIPE, text=True, env=hook_env(folder, log, force))
    with open(out, encoding="utf-8") as f:
        text = f.read()
    err = [ln for ln in p.stderr.splitlines() if ln.strip()]
    return {"exit": p.returncode, "passes": passes(text, kind), "seconds": round(time.time() - t0, 1),
            "records": records(log), "error": err[-1][:240] if err and p.returncode else ""}


def interpreter(python, force=None):
    """(version, default start method) of an interpreter, with the hook's forcing if any."""
    code = ("import multiprocessing as m, os, sys\n"
            "if os.environ.get('W3C_SM_FORCE'): m.set_start_method(os.environ['W3C_SM_FORCE'], force=True)\n"
            "print(sys.version.split()[0], m.get_start_method())")
    env = dict(os.environ, OMP_NUM_THREADS="1")
    env.pop("W3C_SM_FORCE", None)
    if force:
        env["W3C_SM_FORCE"] = force
    return subprocess.run([python, "-c", code], capture_output=True, text=True, env=env).stdout.split()


def describe(name, r):
    by = collections.Counter(f"{x['kind']} {x['method']}" for x in r["records"])
    other = sorted({f"{x['file']}:{x['function']} ({x['kind']}, {x['method']})" for x in r["records"]
                    if x["method"] != "fork"})
    line = (f"  {name}: exit {r['exit']}; last line passes its Do line's test: {r['passes']}; {r['seconds']} s; "
            f"pools and processes: {dict(sorted(by.items())) or 'none'}; not fork: {other or 'none'}")
    return line + (f"; error: {r['error']}" if r["error"] else "")


def main(argv):
    python, force, only = sys.executable, None, None
    a = list(argv)
    while a:
        opt = a.pop(0)
        if opt == "--python":
            python = a.pop(0)
        elif opt == "--force":
            force = a.pop(0)
        elif opt == "--only":
            only = a.pop(0).split(",")
        else:
            raise SystemExit(__doc__)
    folder = tempfile.mkdtemp(prefix="w3c_start_method_")
    version, method = interpreter(python, force)
    print(f"interpreter: CPython {version}, default start method {method}" + (f" (forced: {force})" if force else "")
          + f"; this runner: {os.cpu_count()} logical CPUs", flush=True)
    ok, fork_only = True, True
    for name, args, kind in STEPS:
        if only and name not in only:
            continue
        r = run_step(python, name, args, kind, folder, force)
        print(describe(name, r), flush=True)
        ok &= r["exit"] == 0 and r["passes"]
        fork_only &= all(x["method"] == "fork" for x in r["records"])
    print(f"every command exited with 0 and its last line passed: {ok}; every pool and process took fork: {fork_only}")
    return ok and fork_only


if __name__ == "__main__":
    sys.exit(0 if main(sys.argv[1:]) else 1)
