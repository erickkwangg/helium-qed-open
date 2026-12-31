#!/usr/bin/env python3
"""Task W5, run 59: a probe, not a rule (no value of S_HR): do the state's double-precision fields at Omega = 14
depend on the CPU's math kernels? Exploratory.

    OMP_NUM_THREADS=1 python helium/w5/omega14_kernel_probe.py fields OUT.npz          # default kernels
    OPENBLAS_CORETYPE=Haswell NPY_DISABLE_CPU_FEATURES="X86_V4 AVX512_ICL AVX512_SPR" \
        OMP_NUM_THREADS=1 python helium/w5/omega14_kernel_probe.py fields OUT2.npz     # AVX2-only kernels
    python helium/w5/omega14_kernel_probe.py compare OUT.npz OUT2.npz

Why (NOTES 68c): rule SP11's row (14, 8, 1000), whose parts ran on an Intel Xeon 6975P-C, and SP10's row
(14, 8, 1500), whose parts ran on an AMD EPYC 7763, differ in every component of Af and Bf by about 6e-8 relative,
far above the rounding of long-double sums. The state's fields at each point are formed in double precision, as
sp6_shr_p_ld.vectors_free_ld forms them (Evaluator2 on the state's float coefficients, pfree_trial.phi_fields and
psi_from_phi), through numpy's and OpenBLAS's CPU-dependent kernels. This probe forms those fields on the first
chunk of 1000 points of the order-8 rule with the lines vectors_free_ld uses, under two kernel settings in two
processes, and compares them. It changes no rule, value, total or table.
"""

import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sp6_shr_p_ld as sp6  # noqa: E402,F401  (sets the import paths)
import ea_prime as ep  # noqa: E402
import pfree_trial as pf  # noqa: E402
import sp1_shr_p as sp1  # noqa: E402
import sp11_shr_p_chunk14 as sp11  # noqa: E402
from hessian import Evaluator2  # noqa: E402

OMEGA, N_ORDER, CHUNK = 14, 8, 1000


def fields(out):
    st, S, H = sp1.solve_p(OMEGA, prec=512)
    ev = Evaluator2(st.float_coefficients())
    r1, r2, r, w, *_ = ep.log_rule(N_ORDER)
    sl = slice(0, CHUNK)
    phis = pf.phi_fields(ev, r1[sl], r2[sl], r[sl])
    psi, grad, hess = pf.psi_from_phi(*phis)
    np.savez(out, psi=psi, grad=grad, hess=hess)
    host = sp11.host_info()
    try:                                   # the largest |coefficient| of the state, if the values are numbers
        host["largest_abs_coefficient"] = float(max(abs(float(v)) for v in st.float_coefficients().values()))
    except (TypeError, ValueError, AttributeError):
        host["largest_abs_coefficient"] = None
    pathlib.Path(str(out) + ".host.json").write_text(json.dumps(host) + "\n")
    print(out, host["openblas_kernel"], "N", len(st.basis), "E", st.energy.str(22, radius=False))


def compare(a, b):
    A, B = np.load(a), np.load(b)
    ha = json.loads(pathlib.Path(str(a) + ".host.json").read_text())
    hb = json.loads(pathlib.Path(str(b) + ".host.json").read_text())
    print("kernels:", ha["openblas_kernel"], "|", hb["openblas_kernel"], "; AVX512F in numpy:",
          "AVX512F" in (ha["numpy_cpu_features"] or []), "|", "AVX512F" in (hb["numpy_cpu_features"] or []))
    print("largest |coefficient| of the state:", ha.get("largest_abs_coefficient"), "|", hb.get("largest_abs_coefficient"))
    for k in ("psi", "grad", "hess"):
        x, y = A[k], B[k]
        d = np.abs(x - y)
        scale = np.max(np.abs(y))
        print("%-4s identical %s; %d of %d entries differ; largest |difference| %.3e = %.3e of the largest |entry| "
              "(%.3e)" % (k, bool(np.array_equal(x, y)), int(np.sum(x != y)), x.size, d.max(), d.max() / scale, scale))


if __name__ == "__main__":
    if sys.argv[1] == "fields":
        fields(sys.argv[2])
    else:
        compare(sys.argv[2], sys.argv[3])
