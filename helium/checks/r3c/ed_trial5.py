"""R3c (blind checker), run 12: a fifth E_D trial, ed_trial4's family K_m extended to m = 4, 5 (NOTES.md 5ac; what it is read for
was fixed and pushed before any solve; the stores, integrals only, were started first). A diagnostic: no value of E_D is formed,
and nothing is compared with any published or lead value.

K_m: g_j chi_y, g_j chi_z, j = 1..m, g_j = (1 + r/2)^-j. a and beta for j = 1, 2, 3 from ed_trial3's stores, for j = 4, 5 from a
new store (ed_sing.a_beta_damped); alpha for j = 1..5 from a new ed_sing.alpha_family store. Everything else as ed_trial4.py.
    python helium/checks/r3c/ed_trial5.py store-a RULE ; python helium/checks/r3c/ed_trial5.py store-alpha RULE
    python helium/checks/r3c/ed_trial5.py solve                                   # -> out/ed_trial5_run12.json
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
import ed_trial3  # noqa: E402
import ed_trial4  # noqa: E402
import ops  # noqa: E402

NEW = [(0.5, 4), (0.5, 5)]
FAMILY = ed_trial4.FAMILY + NEW
MS = (1, 2, 3, 4, 5)


def spath(rule, part):
    return os.path.join(OUT, "b_vectors", f"ed_single_10_de8_{rule}_family5_{part}.npz")


def store(part, rule):
    t0 = time.time()
    state = ops.load_state(ed_trial3.STATE)
    full = de.de_set(max(ed_trial3.OMEGAS), *ed_trial3.PAIR)
    quad = ops.rule(**eb_store.QUADS[rule])
    meta = ed_trial3._meta(full)
    if part == "a":
        ay, az, beta = ed_sing.a_beta_damped(state, full, quad, NEW)
        np.savez(spath(rule, "a"), a_y=ay, a_z=az, beta=beta, new=np.array(json.dumps(NEW)), **meta)
    else:
        alpha = ed_sing.alpha_family(state, quad, FAMILY)
        np.savez(spath(rule, "alpha"), alpha=alpha, family=np.array(json.dumps(FAMILY)), **meta)
    print(json.dumps({"part": part, "rule": rule, "seconds": round(time.time() - t0, 1)}))


def inputs(rule):
    b, cols, beta, _ = ed_trial4.inputs(rule)
    zn = np.load(spath(rule, "a"))
    zal = np.load(spath(rule, "alpha"))
    for z in (zn, zal):
        assert str(z["keys"]) == str(np.load(ed_trial3.spath(rule, "a"))["keys"])
        assert str(z["energy"]) == str(np.load(ed_trial3.spath(rule, "a"))["energy"])
    cols, beta = list(cols), list(beta)
    for i in range(len(NEW)):
        cols += [zn["a_y"][i], zn["a_z"][i]]
        beta += [zn["beta"][i][0], zn["beta"][i][1]]
    return b, np.array(cols), np.array(beta), zal["alpha"]


def solve():
    import flint
    t0 = time.time()
    full = de.de_set(max(ed_trial3.OMEGAS), *ed_trial3.PAIR)
    i30 = inputs("ladder4q30")
    have40 = os.path.exists(spath("ladder4q40", "a")) and os.path.exists(spath("ladder4q40", "alpha"))
    i40 = inputs("ladder4q40") if have40 else None
    a4 = np.load(ed_trial4.spath("ladder4q30"))["alpha"]
    block = float(np.max(np.abs(i30[3][:6, :6] - a4) / np.abs(a4)))
    z = np.load(ed_trial3.spath("ladder4q30", "a"))
    H, S = de.build_matrices(full, 2)
    flint.ctx.prec = 320
    A = (flint.arb_mat(S) * flint.arb(str(z["energy"])) - flint.arb_mat(H)) * flint.arb.pi() ** 2
    rows = {}
    for om in ed_trial3.OMEGAS:
        idx = [i for i, (_, f) in enumerate(full) if f.a + f.b + f.c <= om]
        rng = np.random.default_rng(3)
        sets = [i30, ed_trial4.probe(i30, rng), ed_trial4.probe(i30, rng)] + ([i40] if have40 else [])
        r = ed_trial4.bordered_general(A, idx, sets, MS)
        row = {"N": len(idx), "plain": r[0]["plain"]}
        for m in MS:
            key = f"K{m}"
            row[key] = dict(r[0][key])
            row[key]["noise"] = max(abs(r[s][key]["value"] - r[0][key]["value"]) for s in (1, 2))
            if have40:
                row[key]["q40 - q30"] = r[3][key]["value"] - r[0][key]["value"]
        rows[f"O{om}"] = row
        print(json.dumps({"Omega": om, "N": len(idx)}), flush=True)      # values are read only after the run
    res = {"trial": "E_D with chi_y, chi_z times (1 + r/2)^-j, j <= m <= 5, NOTES.md 5ac (diagnostic, no value)",
           "family": FAMILY, "rows": rows, "ladder4q40 used": have40, "alpha 6 x 6 block vs ed_trial4, max relative": block,
           "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, "ed_trial5_run12.json" if have40 else "ed_trial5_run12_q30only.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    if sys.argv[1] == "store-a":
        store("a", sys.argv[2])
    elif sys.argv[1] == "store-alpha":
        store("alpha", sys.argv[2])
    else:
        solve()
