"""W3c (blind checker), run 65: the exact products of he_2p_d3_own's contractions by FLINT's multivariate polynomials
(fmpq_mpoly), a drop-in for he_2p_own_d.vdot and he_2p_own_d.tdot (NOTES.md section 78). Run 65 was blind to the lead
(section 0). Exact algebra only: the results must equal the old routines' term by term, which `compare` checks.

Why: run 64's profile put 54 of the omega 2 build's 64 s in pe.mul through he_d2.fprod, a pure-Python double loop over
the monomials r1^p r2^q r^s of two functions (section 77 item 5), and omega 7 would have needed 25 to 30 minutes.

How: a function {(alpha, beta): {(p, q, s): c}} becomes one polynomial in x, y, z per exponent pair, its monomials
shifted by the function's own lowest powers (the negative ones) so that every exponent is >= 0; the multipliers
r_a . r_b (he_2p_own_d.XX, XX2) have no negative powers and need no shift. The bilinear forms are regrouped so that each
component of the left tensor meets one combined right-hand function:

    vdot(V, W) = sum_a V_a [sum_b (r_a . r_b) W_b],
    tdot(T, U) = T_0 [3 U_0 + sum_k XX_k U_k] + sum_ab T_ab [XX_ab U_0 + sum_cd XX2_abcd U_cd],

the same sums as he_2p_own_d's (5 products per tdot instead of 25, 2 per vdot instead of 4). The result goes back to the
dict form with the two shifts undone; keys whose monomials all cancel are kept as empty dicts, as he_d2.fprod keeps them.

Run:  python helium/checks/w3c/he_2p_fastdot.py compare OMEGA   (old against new integrands of the shared state)
      python helium/checks/w3c/he_2p_fastdot.py OMEGA ...       (he_2p_d3_own.shared with the fast products, recorded)
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import he_2p_own_d as od  # noqa: E402

CTX = flint.fmpq_mpoly_ctx.get(("x", "y", "z"), "lex")
KEYS = od.KEYS
_ZERO3 = (0, 0, 0)


def _poly(m, off):
    return CTX.from_dict({(p + off[0], q + off[1], s + off[2]): v for (p, q, s), v in m.items() if v != 0})


XXP = {k: _poly(m, _ZERO3) for k, m in od.XX.items()}
XX2P = {k: _poly(m, _ZERO3) for k, m in od.XX2.items()}


def _shift(funcs):
    """(-min p, -min q, -min s) over every monomial of the given functions, each at least 0."""
    lo = [0, 0, 0]
    for f in funcs:
        for m in f.values():
            for e in m:
                if e[0] < lo[0]:
                    lo[0] = e[0]
                if e[1] < lo[1]:
                    lo[1] = e[1]
                if e[2] < lo[2]:
                    lo[2] = e[2]
    return (-lo[0], -lo[1], -lo[2])


def _conv(f, off):
    return {key: _poly(m, off) for key, m in f.items() if m}


def _lin(terms):
    """sum M F over pairs (F, M): F a function in polynomial form, M a polynomial or an integer."""
    out = {}
    for F, M in terms:
        for key, pf in F.items():
            pr = pf * M
            cur = out.get(key)
            out[key] = pr if cur is None else cur + pr
    return out


def _addto(acc, F, G):
    """acc += F G (exponent pairs add)."""
    for (fa, fb), pf in F.items():
        for (ga, gb), pg in G.items():
            key = (fa + ga, fb + gb)
            pr = pf * pg
            cur = acc.get(key)
            acc[key] = pr if cur is None else cur + pr


def _back(acc, off):
    out = {}
    for key, poly in acc.items():
        out[key] = {(int(e[0]) - off[0], int(e[1]) - off[1], int(e[2]) - off[2]): c for e, c in poly.to_dict().items()}
    return out


def vdot(V, W):
    """sum_j V^j W^j (he_2p_own_d.vdot)."""
    oV, oW = _shift([V.get(1, {}), V.get(2, {})]), _shift([W.get(1, {}), W.get(2, {})])
    Vp = {a: _conv(V.get(a, {}), oV) for a in (1, 2)}
    Wp = {b: _conv(W.get(b, {}), oW) for b in (1, 2)}
    acc = {}
    for a in (1, 2):
        if Vp[a]:
            _addto(acc, Vp[a], _lin([(Wp[b], XXP[(a, b)]) for b in (1, 2)]))
    return _back(acc, (oV[0] + oW[0], oV[1] + oW[1], oV[2] + oW[2]))


def tdot(T, U):
    """sum_ij T^ij U^ij (he_2p_own_d.tdot)."""
    comps = (0,) + KEYS
    oT, oU = _shift([T.get(k, {}) for k in comps]), _shift([U.get(k, {}) for k in comps])
    Tp = {k: _conv(T.get(k, {}), oT) for k in comps}
    Up = {k: _conv(U.get(k, {}), oU) for k in comps}
    acc = {}
    if Tp[0]:
        _addto(acc, Tp[0], _lin([(Up[0], 3)] + [(Up[k], XXP[k]) for k in KEYS]))
    for ab in KEYS:
        if Tp[ab]:
            _addto(acc, Tp[ab], _lin([(Up[0], XXP[ab])] + [(Up[cd], XX2P[ab + cd]) for cd in KEYS]))
    return _back(acc, (oT[0] + oU[0], oT[1] + oU[1], oT[2] + oU[2]))


OLD = {"vdot": od.vdot, "tdot": od.tdot}


def install():
    """Route he_2p_own_d.vdot and .tdot (and so he_2p_d3_own.r3dot and .integrands) through the fast products."""
    od.vdot, od.tdot = vdot, tdot


def uninstall():
    od.vdot, od.tdot = OLD["vdot"], OLD["tdot"]


def canon(f):
    """A function with zero coefficients and empty exponent pairs dropped (for exact comparison)."""
    out = {}
    for key, m in f.items():
        mm = {e: v for e, v in m.items() if v != 0}
        if mm:
            out[key] = mm
    return out


def same(f, g):
    return canon(f) == canon(g)


def compare(omega):
    """Old against new: every integrand of he_2p_d3_own.integrands on the shared state, term by term (exact)."""
    import he_2p_d3_own as m
    st, x, V, E = m.shared_inputs(omega)
    uninstall()
    t0 = time.time()
    I_old, _ = m.integrands(V, E, 2, lam=1)
    t_old = time.time() - t0
    install()
    try:
        t0 = time.time()
        I_new, _ = m.integrands(V, E, 2, lam=1)
        t_new = time.time() - t0
    finally:
        uninstall()
    eq = {k: same(I_old[k], I_new[k]) for k in I_old}
    terms = {k: sum(len(v) for v in canon(I_old[k]).values()) for k in I_old}
    return {"omega": omega, "N_P": len(st.basis), "old s": round(t_old, 1), "new s": round(t_new, 1), "equal": eq,
            "monomials": terms}


def run_shared(omega):
    import he_2p_d3_own as m
    install()
    try:
        res = m.shared(omega)
    finally:
        uninstall()
    return res


RECHECK_KEYS = ("A3", "B3 per part", "C3", "D3 per part", "D3 one kappa", "B3 one constant", "FP/N",
                "G3 = -(3XX - 2Yv)/10 - 1/2")


def recheck(omega):
    """he_2p_d3_own.shared with the fast products against the values he_2p_d3_own.json holds for omega (made by the old
    products in run 64), without writing the file: {key: (stored, new, new - stored)} on grid 0, and D3 and B3 on grid 1."""
    import json
    import he_2p_d3_own as m
    stored = json.load(open(m.JSON, encoding="utf-8"))[str(omega)]
    res = run_shared(omega)
    out = {}
    for k in RECHECK_KEYS:
        s, n = float(stored[k]), res["grid 0"][k]
        out[k] = (s, n, n - s)
    for k in ("D3 per part", "B3 per part"):
        s, n = float(stored[f"grid 1 {k}"]), res["grid 1"][k]
        out[f"grid 1 {k}"] = (s, n, n - s)
    out["build s"] = res["build s"]
    return out


def main(argv):
    if argv and argv[0] == "recheck":
        for om in [int(a) for a in argv[1:]]:
            r = recheck(om)
            print(f"recheck omega {om} (fast build {r.pop('build s')} s) against he_2p_d3_own.json (run 64, old products):",
                  flush=True)
            for k, (s, n, d) in r.items():
                print(f"    {k:28s} stored {s!r:24s} fast {n!r:24s} difference {d:.2e}", flush=True)
        return
    if argv and argv[0] == "compare":
        for om in [int(a) for a in argv[1:]] or [2]:
            r = compare(om)
            print(f"omega {om} (N_P {r['N_P']}): old build {r['old s']} s, fast build {r['new s']} s", flush=True)
            for k, v in r["equal"].items():
                print(f"    {k:5s} equal {v}  ({r['monomials'][k]} monomials)", flush=True)
        return
    import json
    import he_2p_d3_own as m
    for om in [int(a) for a in argv]:
        res = run_shared(om)
        m.record(res)
        data = json.load(open(m.JSON, encoding="utf-8"))
        data[str(om)]["made_by"] = ("python helium/checks/w3c/he_2p_fastdot.py (W3c run 65: he_2p_d3_own.shared with "
                                    "the fast products)")
        data[str(om)]["build s"] = repr(res["build s"])
        json.dump(data, open(m.JSON, "w", encoding="utf-8"), indent=1, sort_keys=True)


if __name__ == "__main__":
    main(sys.argv[1:])
