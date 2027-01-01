#!/usr/bin/env python3
"""Task W5, run 93: a scan for values that depend on mpmath's or python-flint's working precision at the moment a
module is imported. Not a rule; it computes no physics value and changes none.

    python helium/w5/import_precision_scan.py [--jobs 4]      # writes import_precision_scan.json and prints
                                                             # the record (import_precision_scan_output.txt)

Why (NOTES 99b). CI's test of stage D12 failed in every completed CI run from run 78 to run 89: D12 parsed its
constant E_MODEL = mp.mpf("-2.133") when the module was imported, at whatever precision mpmath had then. The
committed record was made in a fresh process, at 53 bits; in CI, pytest imports every test file of a shard before it
runs any, and one imported earlier had left mpmath at more digits. Run 90 fixed D12 and noted the lesson "not
checked across the repository". This file checks it for W5's code and W5's test files, in two parts.

Part 1, sources (static, the whole repository). Code that sets mpmath's or python-flint's global precision while a
module is being imported: an assignment to `<mp>.dps`, `<mp>.prec`, `<flint>.ctx.dps` or `<flint>.ctx.prec` that
runs at import, i.e. in the module body (also inside module-level if/try/with/for blocks and class bodies), but not
inside a function, a lambda or an `if __name__ == "__main__":` block. Each `.py` file under `helium/` and `tests/` is
parsed with `ast`; nothing is imported. A context manager (`mp.workdps`, `mp.workprec`, `flint.ctx.workprec`)
restores the precision and is not a source. A source changes every value that later imports compute with mpmath,
in the same process. What the static part cannot see: a precision set by a function that module-level code calls.
The dynamic part below sees that for the files it imports.

Part 2, sinks (dynamic, W5's modules `helium/w5/*.py` and W5's test files `tests/test_w5_*.py`). Each file is
imported in a fresh process twice: once with mpmath and python-flint at their defaults (53 bits), once with both at
50 digits (mpmath's prec 169; flint's the same). In each, every mpmath or flint number the import created is
fingerprinted exactly: the module's globals, the default arguments of its functions and the attributes of its
classes, searched into dicts, lists, tuples and sets (to depth 6). mpf and mpc by their exact binary form, an
mpmath matrix element by element, flint arb and acb by their midpoints' exact (mantissa, exponent) and their radii.
A **sink** is a fingerprint that differs between the two imports: a number made at import whose value depends on
the precision current then. The same process also records the precision after the import: if the import changed
it, the file is a source (it leaves mpmath or flint at another precision for the files imported after it).
Each process runs in a temporary copy of the repository (`git worktree`, at HEAD), so that any file an import
writes cannot touch the working tree; the copy's `git status` after the scan is recorded.

A sink is harmless if nothing compared exactly depends on it (a tolerance, say). It is a hazard like D12's if a
committed record or a test's exact comparison depends on it; the output lists every sink with its name and value at
both precisions, so each can be read.

Limits: the dynamic part imports W5's files only (not every module in the repository), and finds only numbers that
an import stores where the search reaches (not, say, inside an instance's attributes or a closure, or a cache).
A file whose import fails or times out is listed as such; its values are not scanned.
"""

import argparse
import ast
import concurrent.futures
import json
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile
import time

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT_JSON = HERE / "import_precision_scan.json"

# The directories the W5 tests put on sys.path (the union over tests/test_w5_*.py, run 93); helium/w5 first.
PATH_DIRS = ("helium/w5", "helium/w3", "helium/w2", "helium/wavefunctions", "helium/checks/h5",
             "helium/checks/h3", "helium/checks/c0")
HIGH_DPS = 50
TIMEOUT_S = 600
PREC_ATTRS = ("dps", "prec")


# ---------------------------------------------------------------------------------------------------------------
# Part 1: sources, by parsing (no import)

def _is_main_guard(node):
    """`if __name__ == "__main__":` (either order of the comparison)."""
    if not isinstance(node, ast.If) or not isinstance(node.test, ast.Compare):
        return False
    t = node.test
    if len(t.ops) != 1 or not isinstance(t.ops[0], ast.Eq):
        return False
    sides = [t.left, t.comparators[0]]
    names = [s for s in sides if isinstance(s, ast.Name) and s.id == "__name__"]
    consts = [s for s in sides if isinstance(s, ast.Constant) and s.value == "__main__"]
    return bool(names) and bool(consts)


def _dotted(node):
    """'a.b.c' for an attribute chain of names, else None."""
    parts = []
    while isinstance(node, ast.Attribute):
        parts.append(node.attr)
        node = node.value
    if isinstance(node, ast.Name):
        parts.append(node.id)
        return ".".join(reversed(parts))
    return None


def _import_time_statements(body):
    """The statements of a module body that run at import, recursively through module-level compound statements
    and class bodies; not function bodies, not `if __name__ == "__main__":` blocks."""
    for node in body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda)):
            continue
        if _is_main_guard(node):
            yield from _import_time_statements(node.orelse)
            continue
        yield node
        if isinstance(node, ast.ClassDef):
            yield from _import_time_statements(node.body)
        elif isinstance(node, (ast.If, ast.For, ast.While, ast.With, ast.AsyncFor, ast.AsyncWith)):
            yield from _import_time_statements(node.body)
            yield from _import_time_statements(getattr(node, "orelse", []))
        elif isinstance(node, ast.Try) or (hasattr(ast, "TryStar") and isinstance(node, ast.TryStar)):
            yield from _import_time_statements(node.body)
            for h in node.handlers:
                yield from _import_time_statements(h.body)
            yield from _import_time_statements(node.orelse)
            yield from _import_time_statements(node.finalbody)
        elif isinstance(node, ast.Match):
            for case in node.cases:
                yield from _import_time_statements(case.body)


def _mp_names(tree):
    """Names that refer to mpmath's context or python-flint's ctx in this file: `import mpmath as X` gives X.mp;
    `from mpmath import mp as Y` gives Y; `import flint as F` gives F.ctx; `from flint import ctx as C` gives C."""
    ctx = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                if a.name == "mpmath":
                    ctx.add((a.asname or "mpmath") + ".mp")
                elif a.name == "flint":
                    ctx.add((a.asname or "flint") + ".ctx")
        elif isinstance(node, ast.ImportFrom) and node.module in ("mpmath", "flint") and node.level == 0:
            for a in node.names:
                if (node.module, a.name) in (("mpmath", "mp"), ("flint", "ctx")):
                    ctx.add(a.asname or a.name)
    return ctx


def static_sources(paths, root=ROOT):
    """Every import-time assignment to a precision attribute of mpmath's context or flint's ctx in the files."""
    found = []
    failed = []
    for path in paths:
        rel = str(path.relative_to(root))
        try:
            tree = ast.parse(path.read_text(encoding="utf-8"), filename=rel)
        except (SyntaxError, UnicodeDecodeError) as exc:
            failed.append({"file": rel, "error": f"{type(exc).__name__}: {exc}"})
            continue
        ctx = _mp_names(tree)
        # `import mpmath as mp` makes `mp.mp` the context; `mp.dps = ...` on the module object sets nothing, but
        # many files write `mp.mp.dps`; both the context and the module-level spelling are checked, so that a
        # spelling that does nothing is listed too (marked).
        modules = {c.rsplit(".", 1)[0] for c in ctx if "." in c}
        for stmt in _import_time_statements(tree.body):
            targets = []
            if isinstance(stmt, ast.Assign):
                targets = stmt.targets
            elif isinstance(stmt, (ast.AugAssign, ast.AnnAssign)):
                targets = [stmt.target]
            for t in targets:
                for sub in ast.walk(t):
                    if isinstance(sub, ast.Attribute) and sub.attr in PREC_ATTRS:
                        owner = _dotted(sub.value)
                        if owner is None:
                            continue
                        if owner in ctx:
                            kind = "sets the context"
                        elif owner in modules:
                            kind = "sets an attribute of the module object (no effect on the context)"
                        else:
                            continue
                        found.append({"file": rel, "line": stmt.lineno, "code": ast.unparse(stmt)[:160],
                                      "kind": kind})
    return found, failed


# ---------------------------------------------------------------------------------------------------------------
# Part 2: sinks, by importing in fresh processes

WORKER = r'''
import importlib.util, json, sys, types
import mpmath
try:
    import flint
except ImportError:
    flint = None

root, path, high, dirs = sys.argv[1], sys.argv[2], sys.argv[3] == "high", json.loads(sys.argv[4])
for d in reversed(dirs):
    sys.path.insert(0, root + "/" + d)
if high:
    mpmath.mp.dps = HIGH_DPS
    if flint is not None:
        flint.ctx.dps = HIGH_DPS
prec_before = (mpmath.mp.prec, flint.ctx.prec if flint is not None else None)

def fp(x):
    """An exact fingerprint of an mpmath or flint number, else None."""
    if isinstance(x, mpmath.mpf):
        return ["mpf", repr(x._mpf_)]
    if isinstance(x, mpmath.mpc):
        return ["mpc", repr(x._mpc_)]
    if isinstance(x, mpmath.matrix):
        return ["matrix", [fp(v) for v in x]]
    if flint is not None:
        if isinstance(x, flint.arb):
            return ["arb", repr(x.mid().man_exp()), repr(x.rad().man_exp())]
        if isinstance(x, flint.acb):
            return ["acb", fp(x.real), fp(x.imag)]
    return None

found = {}
def walk(x, name, depth, seen):
    f = fp(x)
    if f is not None:
        found[name] = [f, mpmath.nstr(x, 20) if not (flint is not None and isinstance(x, (flint.arb, flint.acb)))
                       else x.str(20)]
        return
    if depth > 6 or id(x) in seen:
        return
    if isinstance(x, dict):
        seen.add(id(x))
        for k, v in list(x.items())[:20000]:
            walk(v, f"{name}[{k!r}]", depth + 1, seen)
    elif isinstance(x, (list, tuple)):
        seen.add(id(x))
        for i, v in enumerate(x[:20000]):
            walk(v, f"{name}[{i}]", depth + 1, seen)
    elif isinstance(x, (set, frozenset)):
        seen.add(id(x))
        for i, v in enumerate(sorted(x, key=repr)[:20000]):
            walk(v, f"{name}{{{i}}}", depth + 1, seen)

status = "ok"
error = None
try:
    spec = importlib.util.spec_from_file_location("__scanned__", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["__scanned__"] = mod
    spec.loader.exec_module(mod)
except BaseException as exc:
    status = "import failed"
    error = f"{type(exc).__name__}: {exc}"[:300]
prec_after = (mpmath.mp.prec, flint.ctx.prec if flint is not None else None)
if status == "ok":
    seen = set()
    for key, val in list(vars(mod).items()):
        if key.startswith("__") or isinstance(val, types.ModuleType):
            continue
        if isinstance(val, (types.FunctionType, type)):
            if getattr(val, "__module__", None) != "__scanned__":
                continue
            if isinstance(val, types.FunctionType):
                walk(val.__defaults__ or (), key + ".__defaults__", 0, seen)
                walk(val.__kwdefaults__ or {}, key + ".__kwdefaults__", 0, seen)
            else:
                for ck, cv in list(vars(val).items()):
                    if isinstance(cv, (staticmethod, classmethod)):
                        cv = cv.__func__
                    if isinstance(cv, types.FunctionType):
                        walk(cv.__defaults__ or (), f"{key}.{ck}.__defaults__", 0, seen)
                        walk(cv.__kwdefaults__ or {}, f"{key}.{ck}.__kwdefaults__", 0, seen)
                    elif not ck.startswith("__"):
                        walk(cv, f"{key}.{ck}", 0, seen)
            continue
        walk(val, key, 0, seen)
print("@@RESULT@@" + json.dumps({"status": status, "error": error, "prec_before": prec_before,
                                  "prec_after": prec_after, "values": found}))
'''.replace("HIGH_DPS", str(HIGH_DPS))


def _run_worker(root, rel, level):
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               PYTHONDONTWRITEBYTECODE="1")
    t0 = time.time()
    try:
        proc = subprocess.run([sys.executable, "-c", WORKER, str(root), str(root / rel), level,
                               json.dumps(PATH_DIRS)], capture_output=True, text=True, timeout=TIMEOUT_S,
                              cwd=str(root), env=env)
    except subprocess.TimeoutExpired:
        return {"status": "timed out", "error": f"over {TIMEOUT_S} s", "values": {}, "seconds": TIMEOUT_S}
    seconds = round(time.time() - t0, 1)
    for line in proc.stdout.splitlines():
        if line.startswith("@@RESULT@@"):
            out = json.loads(line[len("@@RESULT@@"):])
            out["seconds"] = seconds
            return out
    return {"status": "worker failed", "error": (proc.stderr or proc.stdout)[-300:], "values": {},
            "seconds": seconds}


def scan_file(root, rel):
    low = _run_worker(root, rel, "low")
    high = _run_worker(root, rel, "high")
    rec = {"file": rel, "status_53": low["status"], "status_high": high["status"],
           "error": low.get("error") or high.get("error"), "seconds": [low["seconds"], high["seconds"]],
           "n_values": len(low["values"]), "sinks": [], "source": None}
    if low["status"] == "ok" and high["status"] == "ok":
        for name in sorted(set(low["values"]) | set(high["values"])):
            a, b = low["values"].get(name), high["values"].get(name)
            if a is None or b is None or a[0] != b[0]:
                rec["sinks"].append({"name": name, "at_53_bits": a[1] if a else None,
                                     "at_50_digits": b[1] if b else None})
        changed = [lv for lv in (low, high) if list(lv["prec_before"]) != list(lv["prec_after"])]
        if changed:
            rec["source"] = [{"before": lv["prec_before"], "after": lv["prec_after"]} for lv in (low, high)]
    return rec


def dynamic_scan(root, files, jobs):
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as ex:
        return list(ex.map(lambda rel: scan_file(root, rel), files))


# ---------------------------------------------------------------------------------------------------------------

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--only", nargs="*", help="scan only these repository-relative files (a dry run; nothing written)")
    args = ap.parse_args(argv)
    t0 = time.time()
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True,
                          check=True).stdout.strip()

    tmp = pathlib.Path(tempfile.mkdtemp(prefix="w5_scan_"))
    wt = tmp / "tree"
    subprocess.run(["git", "worktree", "add", "--detach", str(wt), head], cwd=ROOT, check=True,
                   capture_output=True)
    try:
        # Both parts read the commit (the worktree), not the working tree.
        py_files = sorted(p for d in ("helium", "tests") for p in (wt / d).rglob("*.py"))
        sources, unparsed = static_sources(py_files, wt)
        w5_files = sorted(str(p.relative_to(wt)) for p in (wt / "helium" / "w5").glob("*.py"))
        w5_files = [f for f in w5_files if f != "helium/w5/import_precision_scan.py"]
        test_files = sorted(str(p.relative_to(wt)) for p in (wt / "tests").glob("test_w5_*.py"))
        test_files = [f for f in test_files if f != "tests/test_w5_import_precision.py"]
        files = args.only if args.only else w5_files + test_files
        results = dynamic_scan(wt, files, args.jobs)
        wt_status = subprocess.run(["git", "status", "--porcelain", "--untracked-files=all"], cwd=wt,
                                   capture_output=True, text=True, check=True).stdout.splitlines()
    finally:
        subprocess.run(["git", "worktree", "remove", "--force", str(wt)], cwd=ROOT, capture_output=True)
        subprocess.run(["git", "worktree", "prune"], cwd=ROOT, capture_output=True)
        shutil.rmtree(tmp, ignore_errors=True)       # run 93: the empty temporary directory was left behind

    record = {
        "what": "W5 run 93: import-time precision scan (NOTES 102); not a rule, no physics value",
        "commit": head,
        "python": sys.version.split()[0],
        "high_dps": HIGH_DPS,
        "path_dirs": list(PATH_DIRS),
        "static_files_parsed": len(py_files),
        "static_unparsed": unparsed,
        "static_sources": sources,
        "dynamic_files": len(files),
        "dynamic": results,
        "worktree_status_after_scan": wt_status,
        "seconds": round(time.time() - t0, 1),
    }
    print(report(record))
    if not args.only:
        OUT_JSON.write_text(json.dumps(record, indent=1, sort_keys=True) + "\n")
    return record


def report(rec):
    lines = [f"W5 run 93: import-time precision scan at {rec['commit'][:7]} (Python {rec['python']}); "
             "not a rule, no physics value (NOTES 102)", ""]
    lines.append(f"Part 1, sources (static): {rec['static_files_parsed']} files under helium/ and tests/ parsed; "
                 f"{len(rec['static_unparsed'])} could not be parsed.")
    for u in rec["static_unparsed"]:
        lines.append(f"  not parsed: {u['file']}: {u['error']}")
    ctx_sources = [s for s in rec["static_sources"] if s["kind"] == "sets the context"]
    other = [s for s in rec["static_sources"] if s["kind"] != "sets the context"]
    lines.append(f"  import-time assignments to mpmath's or flint's precision: {len(ctx_sources)}"
                 + (f" (and {len(other)} to an attribute of the module object, which set nothing)" if other else ""))
    for s in rec["static_sources"]:
        tag = "" if s["kind"] == "sets the context" else "   [module object: no effect]"
        lines.append(f"    {s['file']}:{s['line']}: {s['code']}{tag}")
    lines.append("")
    dyn = rec["dynamic"]
    ok = [r for r in dyn if r["status_53"] == "ok" and r["status_high"] == "ok"]
    bad = [r for r in dyn if r not in ok]
    lines.append(f"Part 2, sinks (dynamic): {rec['dynamic_files']} files imported twice each (53 bits; "
                 f"{rec['high_dps']} digits), in a temporary worktree; {len(ok)} imported, {len(bad)} did not.")
    for r in bad:
        lines.append(f"  not scanned: {r['file']}: {r['status_53']} / {r['status_high']}: {r['error']}")
    n_vals = sum(r["n_values"] for r in ok)
    with_vals = sum(1 for r in ok if r["n_values"])
    lines.append(f"  mpmath or flint numbers found at import: {n_vals}, in {with_vals} files")
    sinks = [r for r in ok if r["sinks"]]
    lines.append(f"  files with a sink (a number whose value depends on the precision at import): {len(sinks)}")
    for r in sinks:
        lines.append(f"    {r['file']}: {len(r['sinks'])}")
        for s in r["sinks"][:12]:
            lines.append(f"      {s['name']}: {s['at_53_bits']} (53 bits) / {s['at_50_digits']} "
                         f"({rec['high_dps']} digits)")
        if len(r["sinks"]) > 12:
            lines.append(f"      ... and {len(r['sinks']) - 12} more (import_precision_scan.json)")
    srcs = [r for r in ok if r["source"]]
    lines.append(f"  files whose import changes mpmath's or flint's precision (dynamic sources): {len(srcs)}")
    for r in srcs:
        lines.append(f"    {r['file']}: " + "; ".join(f"{c['before']} -> {c['after']}" for c in r["source"]))
    lines.append("")
    st = rec["worktree_status_after_scan"]
    lines.append(f"The temporary worktree after the scan: {'clean' if not st else str(len(st)) + ' changed paths'}")
    for s in st[:20]:
        lines.append(f"  {s}")
    return "\n".join(lines)


if __name__ == "__main__":
    main()
