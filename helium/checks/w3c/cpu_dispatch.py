"""Rule HE2P-EL's guard gA across kinds of runner: the chain's printouts with numpy's AVX512 code and OpenBLAS's
kernel switched on one machine (W3c run 142; NOTES.md section 161).

Why. Rule HE2P-EL (he_elp.py, NOTES.md section 141) recomputes each part in its own process and asks, as its guard gA,
that every non-empty line of each part's printout occur verbatim in that part's stored printout (he_elp.lines_in); if
a guard fails, the value is exploratory until a deviation says why it may be used. The stored printouts of E_L1
(`he_el1p_rule.py value`, he_el1p_rule_value_output.txt) and E_L3 (`he_el3p.py`, he_el3p_output.txt) will be made by
blind W3c runs in the sandbox after the DGX Spark, and he_elp may run in a later run; E_L2's (he_el2p_output.txt) was
made in run 49. The sandbox's runners are of several kinds (AMD EPYC 7763, without AVX512; EPYC 9V74 and 9V45, with
it). Run 41 (NOTES.md section 54) found that numpy's float64 exp, expm1, log1p and arctanh take other code paths with
AVX512, and that this moved printed digits of rule HE-EL (through he_own_d's double-precision quadrature). On E_L1's
path numpy is imported by he_2p_t2 (the T2 steps, which use he_own_d) and by he_2p_b2. So: does a printout made on one
kind of runner pass gA on another?

What it runs. On the dry runs' sample records (chain_dryrun.make_records: W3c4's 25 commands and W3c2's jobs on samples
of their own sets' bases; never a rule row), chain_dryrun's steps, each in a new process, under two settings of one
machine:
  A  the machine as it is;
  B  numpy's AVX512 dispatch targets disabled (NPY_DISABLE_CPU_FEATURES, B_ENV) and OpenBLAS's Zen kernel
     (OPENBLAS_CORETYPE=Zen): the code paths an EPYC 7763 takes.
  1. step 2 (`he_el1p_rule.py value` with the rule's own defaults: Phi(7)'s and Phi(6)'s constants, u_BC, the D1
     check, the gaps, P_L1(0)) and step 3 (`he_el3p.py`) under A and under B; their printouts compared line by line;
  2. step 4 (he_elp.main, its three parts made inside it as `python he_elp.py` makes them) under B against A's
     printouts and under A against B's, so that gA crosses the settings both ways;
  3. he_elp.part_el2 (E_L2 of 2³P recomputed on its real records by rule HE2P-E2's code) under A and under B against
     the stored he_el2p_output.txt (gA for E_L2; tests/test_w3c_elp_rule.py checks it under A on CI's runners).
Each process reports whether numpy was imported in it and, if so, which of numpy's dispatch targets and which OpenBLAS
kernel were active. On a machine without AVX512 the two settings take the same paths, and the script says so.

Printed: booleans, counts of lines, seconds, memory, numpy's target names and OpenBLAS's kernel name. Never a row
value, I1, I3, E_L, a guard's value or a line of a printout: the printouts stay in a temporary folder.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/cpu_dispatch.py [WORKERS]

Mode `calls FOLDER` (added after the first push): step 2 once more, under A, on the sample records already in FOLDER
(the first run's temporary `el1` folder), with every module it imports loaded first and then each code object recorded
the first time it runs (sys.monitoring, CPython 3.12 or later; also in forked children): those in numpy's package and
those whose names include `np` or `numpy` (code that refers to numpy). Printed: counts and the files' and functions'
names, never a value.
"""
import json
import os
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

B_ENV = {"NPY_DISABLE_CPU_FEATURES": "X86_V4 AVX512_ICL AVX512_SPR", "OPENBLAS_CORETYPE": "Zen"}
SETTINGS = {"A": {}, "B": B_ENV}
PRINTOUTS = {"E_L1": "he_el1p_rule_value_output.txt", "E_L3": "he_el3p_output.txt"}   # he_elp.STORED's names


def openblas_kernel():
    """The kernel numpy's bundled OpenBLAS chose in this process (None if it cannot be asked). Call only where numpy is
    already imported."""
    try:
        import ctypes
        import glob
        import numpy
        libs = sorted(glob.glob(os.path.join(os.path.dirname(os.path.dirname(numpy.__file__)), "numpy.libs",
                                             "*openblas*")))
        fn = ctypes.CDLL(libs[0]).scipy_openblas_get_corename64_
        fn.restype = ctypes.c_char_p
        return fn().decode()
    except (AttributeError, IndexError, OSError):
        return None


def probe(load=False):
    """numpy's state in this process: whether it is imported (imported here first only if load), and if so its active
    dispatch targets and OpenBLAS's kernel."""
    if load:
        import numpy  # noqa: F401
    if "numpy" not in sys.modules:
        return {"numpy": False}
    from numpy._core import _multiarray_umath as m
    return {"numpy": True, "targets": [t for t in m.__cpu_dispatch__ if m.__cpu_features__.get(t)],
            "openblas": openblas_kernel()}


def el2_check():
    """he_elp.part_el2 against the stored he_el2p_output.txt: gA and gB for E_L2, booleans only."""
    import he_elp as P
    t = time.time()
    p = P.part_el2()
    return {"seconds": round(time.time() - t, 1), "gA": bool(P.lines_in(p["text"], P.stored(P.STORED["E_L2"]))),
            "gB": bool(p["guards"])}


EL1_MODULES = ("he_el1p_rule", "he_el1p", "he_el1p_sum", "he_el1p_const", "he_el1p_formula", "he_el1p_pver",
               "he_2p_l1_k0", "he_2p_b2", "he_2p_t2", "he_2p_d1_gap", "he_2p_dpsi", "he_d1_gap", "he_2p_ver_lnk",
               "hyd_2p_pl1_tail", "hyd_el1", "he_el1p_pwf_rows", "he_el1p_rows")
TOOL = 4                                   # a sys.monitoring tool ID that CPython does not reserve (0, 1, 2 and 5 are)


def watch(log):
    """From now on, record each code object the first time it runs (sys.monitoring's PY_START, then DISABLE for that
    code), in this process and in children forked later, into log + '.<pid>': those in numpy's package, and those
    whose names include `np` or `numpy`. Module bodies are skipped (imports). numpy is not imported here."""
    import importlib.util
    spec = importlib.util.find_spec("numpy")
    npdir = os.path.dirname(spec.origin) if spec and spec.origin else None
    mon = sys.monitoring

    def on_start(code, offset):
        f = code.co_filename
        if code.co_name != "<module>" and ((npdir and f.startswith(npdir)) or "np" in code.co_names
                                           or "numpy" in code.co_names):
            with open(f"{log}.{os.getpid()}", "a", encoding="utf-8") as fh:
                fh.write(f"{'numpy' if npdir and f.startswith(npdir) else 'refers'}\t{os.path.basename(f)}\t"
                         f"{code.co_qualname}\n")
        return mon.DISABLE
    mon.use_tool_id(TOOL, "w3c cpu_dispatch")
    mon.register_callback(TOOL, mon.events.PY_START, on_start)
    mon.set_events(TOOL, mon.events.PY_START)


def seen(log):
    """watch's records from every process: {(kind, file, function)}."""
    import glob
    out = set()
    for path in glob.glob(log + ".*"):
        for line in open(path, encoding="utf-8"):
            out.add(tuple(line.rstrip("\n").split("\t")))
    return out


def step(name, args):
    """One step in this (new) process; its result with the probe."""
    import chain_dryrun as C
    if name == "probe":
        return {"probe": probe(load=True)}
    if name == "el1watch":
        import importlib
        folder, out, log = args
        for m in EL1_MODULES:
            importlib.import_module(m)
        watch(log)
        r = C.step_el1(folder, out)
        r["probe"] = probe()
        return r
    r = el2_check() if name == "el2" else C.STEPS[name](*args)
    r["probe"] = probe()
    return r


def start(name, args, setting):
    """Step name in a new process (this file with `_step`) under a setting; the process, not waited for."""
    env = dict(os.environ)
    for k in B_ENV:
        env.pop(k, None)
    env.update(SETTINGS[setting])
    return subprocess.Popen([sys.executable, os.path.abspath(__file__), "_step", name, *args], env=env,
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)


def finish(p):
    """The step's result as JSON, or its error's last line."""
    out, err = p.communicate()
    if p.returncode != 0:
        last = (err.strip().splitlines() or ["(no message)"])[-1]
        return {"error": f"exit {p.returncode}: {last[:300]}"}
    return json.loads(out.strip().splitlines()[-1])


def both(name, args_of):
    """Step name under A and B side by side; args_of(setting) gives its arguments."""
    ps = {s: start(name, args_of(s), s) for s in SETTINGS}
    return {s: finish(p) for s, p in ps.items()}


def compare(text_a, text_b):
    """Two printouts: identical or not, their non-empty line counts, and how many non-empty lines of each do not
    occur in the other (he_elp.lines_in's test, both ways). Counts only."""
    la = [ln for ln in text_a.split("\n") if ln.strip()]
    lb = [ln for ln in text_b.split("\n") if ln.strip()]
    return {"identical": text_a == text_b, "lines A": len(la), "lines B": len(lb),
            "B's not in A": sum(1 for ln in lb if ln not in text_a),
            "A's not in B": sum(1 for ln in la if ln not in text_b)}


def read(path):
    return open(path, encoding="utf-8").read() if os.path.exists(path) else None


def describe(pr):
    if not pr.get("numpy"):
        return "numpy not imported"
    return f"numpy targets {', '.join(pr['targets']) or 'baseline only'}; OpenBLAS {pr['openblas']}"


def main(argv):
    import chain_dryrun as C
    workers = int(argv[0]) if argv else 2
    t0 = time.time()
    tmp = tempfile.mkdtemp(prefix="w3c_cpu_dispatch_")
    f1, f3 = os.path.join(tmp, "el1"), os.path.join(tmp, "el3")
    out = {s: os.path.join(tmp, f"printouts_{s}") for s in SETTINGS}
    for d in (f1, f3, *out.values()):
        os.makedirs(d)
    print(f"Rule HE2P-EL's gA across kinds of runner (W3c run 142): the chain's steps on sample records under A (this "
          f"machine as it is) and B ({' '.join(f'{k}={v}' for k, v in B_ENV.items())}: an EPYC 7763's code paths); "
          f"{workers} workers; records and printouts under /tmp, not shown. Never a rule row; no row value, I1, I3, "
          f"E_L, guard value or printout line printed.", flush=True)
    pr = both("probe", lambda s: [])
    for s in SETTINGS:
        print(f"  setting {s}, a fresh process with numpy imported: {describe(pr[s]['probe'])}", flush=True)
    differ = pr["A"]["probe"] != pr["B"]["probe"]
    print(f"  the two settings take different code paths on this machine: {differ}", flush=True)
    rec = C.make_records(f1, f3, workers)
    ok = not rec["W3c4 failed"] and rec["W3c2 all ran"]
    print(f"  sample records: W3c4's {rec['W3c4 commands']} commands, failed: {', '.join(rec['W3c4 failed']) or 'none'}"
          f" ({rec['W3c4 seconds']} s); W3c2's jobs and merges, all ran: {rec['W3c2 all ran']} "
          f"({rec['W3c2 seconds']} s)", flush=True)
    same = {}
    for name, label, part, args in (("el1", "step 2, `he_el1p_rule.py value`", "E_L1", lambda s: [f1, out[s]]),
                                    ("el3", "step 3, `he_el3p.py`", "E_L3", lambda s: [f3, out[s]])):
        r = both(name, args)
        bad = [s for s in SETTINGS if "error" in r[s]]
        ok &= not bad
        if bad:
            print(f"  {label}: FAILED under {', '.join(bad)}: " + "; ".join(r[s]["error"] for s in bad), flush=True)
            continue
        cmp = compare(*(read(os.path.join(out[s], PRINTOUTS[part])) for s in SETTINGS))
        same[part] = cmp["identical"]
        b_not_a, a_not_b = cmp["B's not in A"], cmp["A's not in B"]
        print(f"  {label}, under A and B side by side: ran ({r['A']['seconds']} and {r['B']['seconds']} s, "
              f"{r['A']['peak GB']} and {r['B']['peak GB']} GB at most); in A: {describe(r['A']['probe'])}; in B: "
              f"{describe(r['B']['probe'])}", flush=True)
        print(f"    printouts identical: {cmp['identical']} ({cmp['lines A']} and {cmp['lines B']} non-empty lines; "
              f"B's not in A: {b_not_a}, A's not in B: {a_not_b})", flush=True)
    ps = {s: start("elp", [f1, f3, out["B" if s == "A" else "A"]], s) for s in SETTINGS}
    r4 = {s: finish(p) for s, p in ps.items()}
    ga = {}
    for s in SETTINGS:
        other = "B" if s == "A" else "A"
        if "error" in r4[s]:
            ok = False
            print(f"  step 4, he_elp under {s} against {other}'s printouts: FAILED: {r4[s]['error']}", flush=True)
            continue
        ga[s] = all(r4[s]["gA"].values())
        print(f"  step 4, he_elp under {s} against {other}'s printouts ({r4[s]['seconds']} s; {describe(r4[s]['probe'])})"
              f": gA " + ", ".join(f"{p} {v}" for p, v in r4[s]["gA"].items()) + f" -> {ga[s]}", flush=True)
    r2 = both("el2", lambda s: [])
    for s in SETTINGS:
        if "error" in r2[s]:
            ok = False
            print(f"  part_el2 under {s}: FAILED: {r2[s]['error']}", flush=True)
            continue
        print(f"  part_el2 under {s} (E_L2's real records) against the stored he_el2p_output.txt ({r2[s]['seconds']} s;"
              f" {describe(r2[s]['probe'])}): gA {r2[s]['gA']}, gB {r2[s]['gB']}", flush=True)
    held = ok and len(ga) == 2 and all(ga.values()) and all(r2[s].get("gA") for s in SETTINGS)
    print(f"  {round(time.time() - t0)} s in all; every step ran: {ok}; the settings differ here: {differ}; gA held "
          f"across the settings, both ways, and E_L2's against its stored printout: {held}")
    return held


def calls(folder):
    """Mode `calls FOLDER`: step 2 under A with watch on; prints counts and names only."""
    t0 = time.time()
    tmp = tempfile.mkdtemp(prefix="w3c_cpu_dispatch_calls_")
    log = os.path.join(tmp, "seen")
    print(f"Mode calls (W3c run 142): `he_el1p_rule.py value` (step 2) under A on the sample records in {folder}, its "
          f"modules loaded first ({len(EL1_MODULES)}), then each code object recorded the first time it runs (numpy's "
          f"own, and code whose names include np or numpy); names and counts only.", flush=True)
    r = finish(start("el1watch", [folder, tmp, log], "A"))
    if "error" in r:
        print(f"  FAILED: {r['error']}")
        return False
    got = seen(log)
    npk = sorted({(f, q) for k, f, q in got if k == "numpy"})
    ref = sorted({(f, q) for k, f, q in got if k == "refers"})
    print(f"  ran ({r['seconds']} s; {describe(r['probe'])}); {len(npk)} functions of numpy's package ran, in "
          f"{len({f for f, _ in npk})} of its files; {len(ref)} other functions that refer to numpy ran")
    for f, q in ref:
        print(f"    refers to numpy: {f} {q}")
    for f in sorted({f for f, _ in npk}):
        qs = sorted(q for g, q in npk if g == f)
        print(f"    numpy's {f}: {len(qs)} ({', '.join(qs[:6])}{', ...' if len(qs) > 6 else ''})")
    print(f"  {round(time.time() - t0)} s in all")
    return True


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "_step":
        print(json.dumps(step(sys.argv[2], sys.argv[3:])))
    elif len(sys.argv) > 2 and sys.argv[1] == "calls":
        sys.exit(0 if calls(sys.argv[2]) else 1)
    else:
        sys.exit(0 if main(sys.argv[1:]) else 1)
