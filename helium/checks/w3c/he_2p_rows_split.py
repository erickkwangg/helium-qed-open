"""W3c (blind checker), run 65: the subtracted rows kR_N(k)/10 of P_L3 for 2³P by he_2p_sub_rows' fast route, in two
jobs by channel group (odd: ³Fᵒ, ³Dᵒ, ³Pᵒ; even: ³S, ³Pᵉ, ³Dᵉ), so that a large basis fits the sandbox's 30-minute
guideline; then the two parts summed (NOTES.md section 78). Pointwise rows only: no integral over k, no QED number.
Every number is an estimate.

The rows are sums over the six channels (he_2p_a3_fit.rows: k R_N/10 = -k sum_L Q_L(k), A3_N = sum_L A3_L), so each
job's part is exact on its own, and the sum equals one job over all six channels. `combine` appends the summed block to
he_2p_a3_fit_output.txt in that file's format, so he_2p_a3_fit.stored() reads it.

Run:  python helium/checks/w3c/he_2p_rows_split.py part OMEGA LADDER odd|even      (LADDER: R2 or HALF)
      python helium/checks/w3c/he_2p_rows_split.py combine OMEGA LADDER
"""
import json
import os
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_2p_a3_fit as af  # noqa: E402

LADDERS = {"R2": af.R2, "HALF": af.HALF, "R4": af.R4, "std5": tuple("5 10 40 160 640 2560".split())}
KS = tuple(af.W5)


def part_path(omega, ladder, group):
    return os.path.join(HERE, "he_2p_rows_split", f"omega{omega}_{ladder}_{group}.json")


def part(omega, ladder, group, ks=KS, save=True):
    import flint
    import he_2p_sub_rows as R
    chans = R.ODD if group == "odd" else R.EVEN
    t0 = time.time()
    sr = R.SubRows(omega, LADDERS[ladder], 384, chans, None, fast_build=True, fprec=384)
    with sr._ctx():
        A3N = sum((d["A3"] for d in sr.data.values()), flint.arb(0))
    tb = time.time() - t0
    print(f"  {group}: bases {', '.join(f'{L} {d['n']}' for L, d in sr.data.items())}; A3_N part = {A3N.str(12)}; "
          f"built in {tb:.1f} s", flush=True)
    out = {"omega": omega, "ladder": ladder, "group": group, "channels": list(chans),
           "bases": {L: d["n"] for L, d in sr.data.items()}, "A3N": A3N.mid().str(40, radius=False),
           "build s": round(tb, 1), "rows": {}}
    with sr._ctx():
        for k in ks:
            t = time.time()
            kk = flint.arb(k)
            q = sum((sr.fast(L, kk)[0] for L in sr.data), flint.arb(0))
            val = (-kk * q).mid()
            out["rows"][str(k)] = val.str(40, radius=False)
            print(f"  {group} k = {k}: part of k R_N/10 = {mp.nstr(mp.mpf(out['rows'][str(k)]), 16)} "
                  f"({time.time() - t:.1f} s)", flush=True)
    if save:
        os.makedirs(os.path.dirname(part_path(omega, ladder, group)), exist_ok=True)
        json.dump(out, open(part_path(omega, ladder, group), "w", encoding="utf-8"), indent=1)
    return out


def combine(omega, ladder, write=True):
    mp.mp.dps = 40
    a = json.load(open(part_path(omega, ladder, "odd"), encoding="utf-8"))
    b = json.load(open(part_path(omega, ladder, "even"), encoding="utf-8"))
    ks = [k for k in a["rows"] if k in b["rows"]]
    rows = {int(k): mp.mpf(a["rows"][k]) + mp.mpf(b["rows"][k]) for k in ks}
    A3N = mp.mpf(a["A3N"]) + mp.mpf(b["A3N"])
    bases = {**a["bases"], **b["bases"]}
    lad = " ".join(LADDERS[ladder])
    head = (f"== he_2p_a3_fit.rows({omega}, {'half-like ladder ' if ladder == 'HALF' else ''}{lad}, ks = "
            f"{', '.join(ks)}) (W3c run 65: by he_2p_rows_split.py, odd and even channels in two jobs, summed)")
    lines = [head, f"  bases {', '.join(f'{L} {n}' for L, n in bases.items())}; A3_N = [{mp.nstr(A3N, 13)} +/- 1e-10]; "
                   f"built in {a['build s']} s and {b['build s']} s (two jobs side by side)"]
    for k in sorted(rows):
        lines.append(f"  k = {k}: k R_N/10 = {mp.nstr(rows[k], 16)}")
    text = "\n".join(lines) + "\n"
    if write:
        with open(af.OUT, "a", encoding="utf-8") as f:
            f.write(text)
    print(text, end="")
    return rows, A3N


def density(omegas=(3, 4)):
    """HALF - R2 (ratio sqrt 2 against ratio 2, the same reach) of the stored rows at each common k and in A3_N, by omega,
    with R2 - R4 beside it where stored (section 76's density step), and the ratio of the HALF - R2 steps between the
    omegas."""
    mp.mp.dps = 40
    st = af.stored()
    out, lines = {}, ["HALF - R2 (and R2 - R4) of the stored rows k R_N/10, by omega (he_2p_rows_split.density):"]
    for om in omegas:
        h, r, q = st.get((om, af.HALF)), st.get((om, af.R2)), st.get((om, af.R4))
        if not (h and r):
            continue
        ks = sorted(k for k in h if k != "A3N" and k in r)
        out[om] = {k: h[k] - r[k] for k in ks}
        out[om]["A3N"] = h["A3N"] - r["A3N"]
        for k in ks + ["A3N"]:
            r4 = f"   R2 - R4 {mp.nstr(r[k] - q[k], 4)}" if (q and k in q) else ""
            lines.append(f"  omega {om} k = {k}: HALF - R2 {mp.nstr(out[om][k], 4)}{r4}")
    if len(out) == 2:
        a, b = sorted(out)
        for k in out[a]:
            if k in out[b] and out[a][k] != 0:
                lines.append(f"  k = {k}: (HALF - R2) at omega {b} / at omega {a} = {mp.nstr(out[b][k] / out[a][k], 3)}")
    print("\n".join(lines), flush=True)
    return out, lines


if __name__ == "__main__":
    if sys.argv[1] == "density":
        density()
    if sys.argv[1] == "part":
        part(int(sys.argv[2]), sys.argv[3], sys.argv[4], ks=tuple(int(k) for k in sys.argv[5:]) or KS)
    elif sys.argv[1] == "combine":
        combine(int(sys.argv[2]), sys.argv[3])
