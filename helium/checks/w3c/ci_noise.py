"""W3c run 41: the machine noise behind CI's failure at 6796180 (NOTES.md section 54). No new value: it recomputes the
stored rule outputs' inputs on the numpy code path of the machine it runs on, and compares two such runs.

`run` prints numpy's code path for exp, expm1, log1p and arctanh (float64), psi's own A2, B, C, D for omega_psi 5, 6, 7
(he_el2.psi_constants: he_own_d's float64 quadrature, the only float64 step on rule HE-E2's and HE-EL's paths), and the
lines of rule HE-EL (he_el.main) that differ from he_el_output.txt. `compare` prints the differences of two runs.

    python helium/checks/w3c/ci_noise.py run > /tmp/v4.txt
    NPY_DISABLE_CPU_FEATURES=X86_V4 python helium/checks/w3c/ci_noise.py run > /tmp/v3.txt     (numpy without AVX512)
    python helium/checks/w3c/ci_noise.py compare /tmp/v4.txt /tmp/v3.txt
"""
import contextlib
import io
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402


def run():
    info = np.lib.introspect.opt_func_info(func_name="^(exp|expm1|log1p|arctanh)$", signature="float64.*")
    print("numpy", np.__version__, "paths:", ", ".join(f"{f} {d['current']}" for f, v in sorted(info.items())
                                                       for d in v.values()))
    import he_el2
    for om in (5, 6, 7):
        c = he_el2.psi_constants(om)
        print(f"const {om} " + " ".join(f"{k} {mp.nstr(v, 20)}" for k, v in c.items()))
    import he_el
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        res = he_el.main()
    stored = open(os.path.join(HERE, "he_el_output.txt"), encoding="utf-8").read()
    bad = [line for line in buf.getvalue().split("\n") if line.strip() and line not in stored]
    print(f"rule HE-EL: {len(bad)} printed lines differ from he_el_output.txt; guards "
          + ", ".join(f"{g} {v}" for g, v in res["guards"].items()))
    for line in bad:
        print("  differs:", line)


def compare(a, b):
    def consts(path):
        out = {}
        for line in open(path, encoding="utf-8"):
            if line.startswith("const "):
                s = line.split()
                out[int(s[1])] = {s[i]: mp.mpf(s[i + 1]) for i in range(2, len(s), 2)}
            elif line.startswith("numpy"):
                print(f"{os.path.basename(path)}: {line.strip()}")
        return out
    mp.mp.dps = 30
    ca, cb = consts(a), consts(b)
    for om in sorted(ca):
        print(f"omega_psi {om}: |difference| " + ", ".join(f"{k} {mp.nstr(abs(ca[om][k] - cb[om][k]), 2)}"
                                                            for k in ca[om]))


if __name__ == "__main__":
    mp.mp.dps = 40
    if sys.argv[1] == "run":
        run()
    else:
        compare(sys.argv[2], sys.argv[3])
