"""R3c (blind checker), run 12: a third E_D trial, chi_D times a damping factor g(r) = (1 + gamma r)^-k (NOTES.md 5y; what it
is read for was fixed and pushed before any store or solve). A diagnostic: no value of E_D is formed, and nothing is compared
with any published or lead value.

As ed_trial2.py (psi = S(10); run 10's response basis, de.py's single pair (5/2, 4/5), kinds 1 and 3, Omega = 4 to 8 as nested
subsets, 330 functions; 'one' = one free coefficient for g chi_D, 'two' = one each for g chi_y and g chi_z), for each damping
in DAMPS (None = run 11's undamped chi_D). The plain source vector b is run 10's store; a, beta, alpha of the damped functions by
ed_sing.a_beta_damped and ed_sing.alpha_damped on ladder4q30 and, as the quadrature check, on ladder4q40. Two noise probes
(relative 1e-13 on every input of the chi functions, seed 3), as in run 11.
    python helium/checks/r3c/ed_trial3.py store-a RULE ; python helium/checks/r3c/ed_trial3.py store-alpha RULE
    python helium/checks/r3c/ed_trial3.py solve                                  # -> out/ed_trial3_run12.json
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import de  # noqa: E402
import eb_store  # noqa: E402
import ed_sing  # noqa: E402
import ed_trial2  # noqa: E402
import ops  # noqa: E402

STATE = ed_trial2.STATE
OMEGAS = ed_trial2.OMEGAS
PAIR = ed_trial2.PAIR
DAMPS = [None, (0.25, 1), (0.5, 1), (1.0, 1), (0.25, 2), (0.5, 2), (1.0, 2), (0.5, 3)]


def spath(rule, part):
    return os.path.join(OUT, "b_vectors", f"ed_single_10_de8_{rule}_damp_{part}.npz")


def _meta(full):
    with open(STATE) as fh:
        energy = json.load(fh)["energy"]
    return dict(energy=np.array(energy), keys=np.array(json.dumps([[k, f.a, f.b, f.c] for k, f in full])),
                damps=np.array(json.dumps(DAMPS)))


def store(part, rule):
    t0 = time.time()
    state = ops.load_state(STATE)
    full = de.de_set(max(OMEGAS), *PAIR)
    quad = ops.rule(**eb_store.QUADS[rule])
    if part == "a":
        ay, az, beta = ed_sing.a_beta_damped(state, full, quad, DAMPS)
        np.savez(spath(rule, "a"), a_y=ay, a_z=az, beta=beta, **_meta(full))
    else:
        alpha = ed_sing.alpha_damped(state, quad, DAMPS)
        np.savez(spath(rule, "alpha"), alpha=alpha, **_meta(full))
    print(json.dumps({"part": part, "rule": rule, "N": len(full), "seconds": round(time.time() - t0, 1)}))


def _variant(rule, i):
    """The inputs of variant i in ed_trial2's form: b (run 10's plain store), a_y, a_z, beta, alpha."""
    za, zal = np.load(spath(rule, "a")), np.load(spath(rule, "alpha"))
    zb = np.load(os.path.join(OUT, "b_vectors", f"ed_single_10_de8_{rule}.npz"))
    for z in (zal, zb):
        assert str(z["keys"]) == str(za["keys"]) and str(z["energy"]) == str(za["energy"])
    assert json.loads(str(za["damps"])) == json.loads(str(zal["damps"])) == [list(d) if d else None for d in DAMPS]
    return {"b": zb["b"], "a_y": za["a_y"][i], "a_z": za["a_z"][i], "beta": za["beta"][i], "alpha": zal["alpha"][i]}


def solve():
    import flint
    t0 = time.time()
    full = de.de_set(max(OMEGAS), *PAIR)
    z = np.load(spath("ladder4q30", "a"))
    assert json.loads(str(z["keys"])) == [[k, f.a, f.b, f.c] for k, f in full]
    E = str(z["energy"])
    have40 = os.path.exists(spath("ladder4q40", "a")) and os.path.exists(spath("ladder4q40", "alpha"))
    H, S = de.build_matrices(full, 2)
    flint.ctx.prec = 320
    A = (flint.arb_mat(S) * flint.arb(E) - flint.arb_mat(H)) * flint.arb.pi() ** 2
    v30 = [_variant("ladder4q30", i) for i in range(len(DAMPS))]
    v40 = [_variant("ladder4q40", i) for i in range(len(DAMPS))] if have40 else None
    old = np.load(os.path.join(OUT, "b_vectors", "ed_single_10_de8_ladder4q30_chiD.npz"))
    check = {k: float(np.max(np.abs(v30[0][k] - old[k])) / np.max(np.abs(old[k]))) for k in ("a_y", "a_z", "beta", "alpha")}
    rows = {}
    for om in OMEGAS:
        idx = [i for i, (_, f) in enumerate(full) if f.a + f.b + f.c <= om]
        sets = []
        for i in range(len(DAMPS)):
            rng = np.random.default_rng(3)
            sets += [ed_trial2._inputs(v30[i]), ed_trial2._inputs(v30[i], rng), ed_trial2._inputs(v30[i], rng)]
            if have40:
                sets.append(ed_trial2._inputs(v40[i]))
        r = ed_trial2.bordered_values(A, idx, sets)
        per = 4 if have40 else 3
        row = {"N": len(idx), "plain": r[0]["plain"]}
        for i, d in enumerate(DAMPS):
            rr = r[per * i:per * (i + 1)]
            ent = {}
            for name in ("one", "two"):
                ent[name] = {"value": rr[0][name], "coef": rr[0][name + (" coef" if name == "one" else " coefs")],
                             "noise": max(abs(rr[k][name] - rr[0][name]) for k in (1, 2))}
                if have40:
                    ent[name]["q40 - q30"] = rr[3][name] - rr[0][name]
            row[json.dumps(d)] = ent
        rows[f"O{om}"] = row
        print(json.dumps({"Omega": om, "N": len(idx)}), flush=True)      # values are read only after the run
    res = {"trial": "E_D with damped chi_D, NOTES.md 5y (diagnostic, no value)", "psi": "S(10)", "pair": PAIR,
           "damps": DAMPS, "rows": rows, "ladder4q40 used": have40,
           "undamped store vs run-11 store, max relative": check, "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, "ed_trial3_run12.json" if have40 else "ed_trial3_run12_q30only.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    if sys.argv[1] == "store-a":
        store("a", sys.argv[2])
    elif sys.argv[1] == "store-alpha":
        store("alpha", sys.argv[2])
    else:
        solve()
