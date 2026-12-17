"""R3c (blind checker), run 13: stores for rule ED-1 (NOTES.md 5ae). Integrals only: no solve, no value.

For psi = S(m) (cache/2S3_single_<m>.json, from solve_states.py m single) and a quadrature rule of eb_store.QUADS:
- 'ab': on the response functions of de.de_set(9, 5/2, 4/5) whose total degree a + b + c lies in [lo, hi], optionally split into
  n contiguous parts (part i): the plain source vector b (run_ed.b_vector) and a_y, a_z, beta of g_j chi_y, g_j chi_z for the
  dampings d_j = (1/2, j), j = 1..jmax (ed_sing.a_beta_damped);
- 'alpha': alpha_family for j = 1..jmax (it does not depend on the response basis);
- 'join': the parts of one 'ab' store joined in order, with checks that they cover the subset exactly once.
Every file records the energy string of psi and the (kind, a, b, c) of its functions, so later solves can check them.
    python helium/checks/r3c/ed_store.py ab M RULE LO HI JMAX [I N]
    python helium/checks/r3c/ed_store.py alpha M RULE JMAX
    python helium/checks/r3c/ed_store.py join M RULE LO HI JMAX N
Run 14 (NOTES.md 5ai): 'abo' is 'ab' on the functions of de_set(OMAX) instead of de_set(9), for the degree-10 functions:
    python helium/checks/r3c/ed_store.py abo M RULE LO HI JMAX OMAX
(for hi <= 9 the subset and its order are the same as with de_set(9): de_set lists kind 1 by total degree, then kind 3.)
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out", "b_vectors")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import de  # noqa: E402
import eb_store  # noqa: E402
import ed_sing  # noqa: E402
import ops  # noqa: E402
import run_ed  # noqa: E402

PAIR = ("5/2", "4/5")
OMEGA_MAX = 9
GAMMA = 0.5


def family(jmax, j0=1):
    return [(GAMMA, j) for j in range(j0, jmax + 1)]


def state_path(m):
    return os.path.join(HERE, "cache", f"2S3_single_{m}.json")


def subset(lo, hi, part=None, nparts=None, omega_max=OMEGA_MAX):
    """The functions of de_set(omega_max) with lo <= a + b + c <= hi (in de_set's order), or part i of n contiguous parts."""
    full = de.de_set(omega_max, *PAIR)
    sel = [(k, f) for k, f in full if lo <= f.a + f.b + f.c <= hi]
    if nparts is None:
        return sel
    cuts = np.array_split(np.arange(len(sel)), nparts)[part]
    return [sel[i] for i in cuts]


def keys(basis):
    return [[k, f.a, f.b, f.c] for k, f in basis]


def path(m, rule, part_name, lo=None, hi=None, jmax=None, i=None, n=None, j0=1):
    name = f"ed1_single_{m}_{rule}_{part_name}"
    if lo is not None:
        name += f"_deg{lo}to{hi}"
    name += f"_j{jmax}" if j0 == 1 else f"_j{j0}to{jmax}"
    if n is not None:
        name += f"_part{i}of{n}"
    return os.path.join(OUT, name + ".npz")


def _energy(m):
    with open(state_path(m)) as fh:
        return json.load(fh)["energy"]


def store_ab(m, rule, lo, hi, jmax, i=None, n=None, quad=None, j0=1, omega_max=OMEGA_MAX):
    """j0 > 1 (run 13's sixth trial, NOTES.md 5ag): only the dampings j0..jmax; b is stored too, as a consistency check.
    omega_max (run 14): the functions are taken from de_set(omega_max)."""
    t0 = time.time()
    state = ops.load_state(state_path(m))
    basis = subset(lo, hi, i, n, omega_max)
    quad = ops.rule(**eb_store.QUADS[rule]) if quad is None else quad
    b = run_ed.b_vector(state, basis, quad)
    ay, az, beta = ed_sing.a_beta_damped(state, basis, quad, family(jmax, j0))
    p = path(m, rule, "ab", lo, hi, jmax, i, n, j0)
    np.savez(p, b=b, a_y=ay, a_z=az, beta=beta, energy=np.array(_energy(m)), keys=np.array(json.dumps(keys(basis))),
             family=np.array(json.dumps(family(jmax, j0))), rule=np.array(rule))
    return p, round(time.time() - t0, 1)


def store_alpha(m, rule, jmax, quad=None, i=None, n=None):
    """i, n: part i of n contiguous parts of the rule's points (their sum is alpha up to rounding; run 13, NOTES.md 5ag)."""
    t0 = time.time()
    state = ops.load_state(state_path(m))
    quad = ops.rule(**eb_store.QUADS[rule]) if quad is None else quad
    if n is not None:
        cut = np.array_split(np.arange(len(quad[3])), n)[i]
        quad = tuple(np.asarray(v)[cut] for v in quad)
    alpha = ed_sing.alpha_family(state, quad, family(jmax))
    p = path(m, rule, "alpha", jmax=jmax, i=i, n=n)
    np.savez(p, alpha=alpha, energy=np.array(_energy(m)), family=np.array(json.dumps(family(jmax))), rule=np.array(rule))
    return p, round(time.time() - t0, 1)


def join(m, rule, lo, hi, jmax, n):
    zs = [np.load(path(m, rule, "ab", lo, hi, jmax, i, n)) for i in range(n)]
    ks = sum((json.loads(str(z["keys"])) for z in zs), [])
    assert ks == keys(subset(lo, hi)), "the parts do not cover the subset in order"
    for z in zs:
        assert str(z["energy"]) == str(zs[0]["energy"]) == _energy(m)
        assert np.array_equal(z["beta"], zs[0]["beta"])
    p = path(m, rule, "ab", lo, hi, jmax)
    np.savez(p, b=np.concatenate([z["b"] for z in zs]), a_y=np.concatenate([z["a_y"] for z in zs], axis=1),
             a_z=np.concatenate([z["a_z"] for z in zs], axis=1), beta=zs[0]["beta"], energy=zs[0]["energy"],
             keys=np.array(json.dumps(ks)), family=zs[0]["family"], rule=np.array(rule))
    return p


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "ab":
        m, rule, lo, hi, jmax = int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
        i, n = (int(sys.argv[7]), int(sys.argv[8])) if len(sys.argv) > 8 else (None, None)
        print(json.dumps(dict(zip(("path", "seconds"), store_ab(m, rule, lo, hi, jmax, i, n)))), flush=True)
    elif cmd == "abj":                                  # ab for the dampings J0..JMAX only: abj M RULE LO HI J0 JMAX
        m, rule, lo, hi, j0, jmax = (int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]),
                                     int(sys.argv[7]))
        print(json.dumps(dict(zip(("path", "seconds"), store_ab(m, rule, lo, hi, jmax, j0=j0)))), flush=True)
    elif cmd == "abo":                                  # ab on de_set(OMAX): abo M RULE LO HI JMAX OMAX (run 14)
        m, rule, lo, hi, jmax, omax = (int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]),
                                       int(sys.argv[7]))
        print(json.dumps(dict(zip(("path", "seconds"), store_ab(m, rule, lo, hi, jmax, omega_max=omax)))), flush=True)
    elif cmd == "alpha":                                # alpha M RULE JMAX [I N]
        i, n = (int(sys.argv[5]), int(sys.argv[6])) if len(sys.argv) > 6 else (None, None)
        print(json.dumps(dict(zip(("path", "seconds"), store_alpha(int(sys.argv[2]), sys.argv[3], int(sys.argv[4]),
                                                                   i=i, n=n)))))
    elif cmd == "join":
        print(join(int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])))
