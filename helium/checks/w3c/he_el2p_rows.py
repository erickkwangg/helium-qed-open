"""W3c run 45: the rows of rule HE2P-E2 (NOTES.md section 59), stored per basis. Pointwise rows only: k P_L2(k) of the
shared 2³P state and its smooth part k S(k) at the 36 nodes of the rule's grid (he_el2p.grid: P0 = [0, 1], P1 = [1, 1e2],
P2 = [1e2, 1e3], 12 nodes each), and the guards. No integral over k is formed here; the rule's value is formed later from
the stored rows only (he_el2p.py).

The rows are he_2p_own_d_shared.trial's (run 44), unchanged in substance: Phi the shared 2³P state at OMEGA
(he_2p_pk.Channels), channels he_2p_channels.chan_for(OMEGA, ..., steep = LADDER) (steep pairs (kappa, 3/5), (kappa, 2),
degree <= OMEGA - 1), the δj source of he_2p_dj, the 2³S pole of the 3S channel deflated:
    P_L2(k) = A_D/(k0 - k) + S(k),  S(k) = smooth 3S part + plain 3Pe and 3De parts,
each solve FLINT's approximate one (algorithm "approx", midpoints only; run 43). Guards stored with the rows:
    (a) at one node per panel, the pole plus smooth sum minus the plain solves of all three channels;
    (b) A_D read off plain 3S solves at k0 -+ 1e-30, minus A_D;
    (c) at k = 0, the solve and the mixed form minus (5/4)<p1^2 + p2^2>/N + 2<1/r>/N (section 50);
    (e) at the top node of P2, k P_L2 from certified solves (FLINT's default algorithm, None) minus the approximate one.

Ladders: r2 = 10, 20, ..., 2 560 (ratio 2; run 38's); half = R3c's STEEP_HALF to 2 560 (ratio sqrt 2; run 39's); t = 10,
160, a smoke test of this script on a small basis, not a basis of the rule (its rows are never integrated).

Output: he_el2p_rows/<LADDER>_w<OMEGA>.json (k as 45-digit strings, k P and k S midpoints at 50 digits, their radii).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_el2p_rows.py OMEGA LADDER [WORKERS [PANELS]]
      (PANELS a comma list of P0, P1, P2, default all; a run of some panels writes <LADDER>_w<OMEGA>_<panels>.json, and
      `merge OMEGA LADDER` joins them)
"""
import json
import multiprocessing as mpc
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

import he_2p_b2 as b2  # noqa: E402  (sets the paths to helium/wavefunctions and R3c's code)
import he_2p_dj as dj  # noqa: E402
import he_el2p  # noqa: E402
import he_pl2 as P  # noqa: E402

LADDERS = {"r2": ("10", "20", "40", "80", "160", "320", "640", "1280", "2560"),
           "half": ("10", "15", "20", "30", "40", "60", "80", "120", "160", "240", "320", "480", "640", "960", "1280",
                    "1920", "2560"),
           "t": ("10", "160")}                    # a smoke test of this script only; not a basis of the rule
OUT = he_el2p.OUT
PREC = 384
ALG = "approx"

_W = {}


def build(omega, ladder):
    import he_2p_channels as hc
    import he_2p_pk as pk
    from states import STATE_SETUPS
    mp.mp.dps = P.DPS
    t0 = time.time()
    steep = LADDERS[ladder]
    ch = pk.Channels(omega, prec=PREC, steep=steep)
    chan = hc.chan_for(omega, STATE_SETUPS["2^3P"]["sets"], 0, steep=steep)
    pb = ch.st.basis
    x = []
    for v in ch.st.x:
        fr = Fraction(v.str(60, radius=False))
        x.append(b2.Q(fr.numerator, fr.denominator))
    dj.set_state(pb, x)
    t1 = time.time()
    dv = {L: dj.d_vector(L, basis) for L, basis in chan.items()}
    p2, ir = dj.state_scalars()
    w = {"ch": ch, "chan": chan, "hc": hc}
    with ch._ctx():
        dd, ll = {}, {}
        for L, basis in chan.items():
            dd[L] = flint.arb_mat([[flint.arb(mp.nstr(v, P.DPS + 5))] for v in dv[L]])
            ll[L] = flint.arb_mat(hc.source_matrix(L, basis, pb, "len")) * flint.arb_mat([[v] for v in ch.st.x])
        d = ch.data["S"]
        cD = (d["s"].transpose() * dd["S"])[0, 0]
        w.update(dd=dd, ll=ll, cD=cD, dperp=dd["S"] - d["Ss"] * cD, AD=hc.WEIGHTS["S"] * d["c"] * cD / ch.N,
                 guard=flint.arb(mp.nstr(mp.mpf(5) / 4 * p2 + 2 * ir, P.DPS)) / ch.N)
    w["times"] = {"state": t1 - t0, "d": time.time() - t1}
    _W.clear()
    _W.update(w)
    return w


def _plain(L, k, alg=ALG):
    w = _W
    ch, hc = w["ch"], w["hc"]
    e = ch.data[L]
    M = e["H"] - (ch.E - k) * e["S"]
    return -hc.WEIGHTS[L] * (w["dd"][L].transpose() * M.solve(e["b"], algorithm=alg))[0, 0] / ch.N


def _smooth_s(k, alg=ALG):
    w = _W
    ch, hc = w["ch"], w["hc"]
    d = ch.data["S"]
    M = d["H"] - (ch.E - k) * d["S"] + d["Ss"] * d["Ss"].transpose()
    return -hc.WEIGHTS["S"] * (w["dperp"].transpose() * M.solve(d["bperp"], algorithm=alg))[0, 0] / ch.N


def _row(job):
    """One node: (k string, k P, k S midpoints and radii, guard values); job = (panel, index, k string, flags)."""
    panel, i, ks, flags = job
    w = _W
    ch = w["ch"]
    t = time.time()
    with ch._ctx():
        k = flint.arb(ks)
        sm = _smooth_s(k) + _plain("Pe", k) + _plain("De", k)
        tot = w["AD"] / (ch.k0 - k) + sm
        out = {"panel": panel, "i": i, "k": ks, "kP": (k * tot).mid().str(50, radius=False),
               "kS": (k * sm).mid().str(50, radius=False), "rad": max((k * tot).rad(), (k * sm).rad()).str(5, radius=False)}
        if "a" in flags:
            plain = _plain("S", k) + _plain("Pe", k) + _plain("De", k)
            out["(a)"] = (tot - plain).mid().str(5, radius=False)
        if "e" in flags:
            cert = (w["AD"] / (ch.k0 - k) + _smooth_s(k, None) + _plain("Pe", k, None)
                    + _plain("De", k, None))
            out["(e)"] = (k * (cert - tot)).mid().str(5, radius=False)
            out["(e) radius"] = (k * cert).rad().str(5, radius=False)
    out["seconds"] = round(time.time() - t, 1)
    return out


def jobs(panels=("P0", "P1", "P2")):
    G = he_el2p.grid()
    out = []
    for panel, i, ks, _ in G:
        if panel not in panels:
            continue
        flags = ""
        if i == 6:
            flags += "a"
        if panel == "P2" and i == he_el2p.N_GRID - 1:
            flags += "e"
        out.append((panel, i, ks, flags))
    return out


def guards_k0():
    """(b) and (c), and the basis's large-k limit (for the record)."""
    w = _W
    ch, hc, chan = w["ch"], w["hc"], w["chan"]
    with ch._ctx():
        delta = flint.arb("1e-30")
        side = [(ch.k0 - k) * _plain("S", k) for k in (ch.k0 - delta, ch.k0 + delta)]
        b = (side[0] + side[1]) / 2 - w["AD"]
        sm0 = _smooth_s(flint.arb(0)) + _plain("Pe", flint.arb(0)) + _plain("De", flint.arb(0))
        tot0 = w["AD"] / ch.k0 + sm0
        mixed = sum((hc.WEIGHTS[L] * (w["dd"][L].transpose() * ch.data[L]["S"].solve(w["ll"][L], algorithm=ALG))[0, 0]
                     for L in chan), flint.arb(0)) / ch.N
        lim = -sum((hc.WEIGHTS[L] * (w["dd"][L].transpose() * ch.data[L]["S"].solve(ch.data[L]["b"], algorithm=ALG))[0, 0]
                    for L in chan), flint.arb(0)) / ch.N
        return {"(b)": b.mid().str(5, radius=False), "P_L2(0)": tot0.mid().str(30, radius=False),
                "mixed(0)": mixed.mid().str(30, radius=False), "guard(0)": w["guard"].mid().str(30, radius=False),
                "(c) solve": (tot0 - w["guard"]).mid().str(5, radius=False),
                "(c) mixed": (mixed - w["guard"]).mid().str(5, radius=False),
                "basis limit": lim.mid().str(20, radius=False)}


def main(omega, ladder, workers=1, panels=("P0", "P1", "P2")):
    t0 = time.time()
    w = build(omega, ladder)
    ch = w["ch"]
    info = {"rule": "HE2P-E2 (NOTES.md section 59)", "made_by": f"he_el2p_rows.py {omega} {ladder} (W3c)",
            "omega": omega, "ladder": ladder, "steep": list(LADDERS[ladder]), "N_P": len(ch.st.basis),
            "sizes": {L: e["n"] for L, e in ch.data.items()}, "E": ch.E.mid().str(60, radius=False),
            "k0": ch.k0.mid().str(50, radius=False), "A_D": w["AD"].mid().str(50, radius=False),
            "solves": ALG, "prec": PREC, "panels": list(panels)}
    info.update(guards_k0())
    js = jobs(panels)
    if workers > 1:
        with mpc.get_context("fork").Pool(workers) as pool:
            rows = pool.map(_row, js, chunksize=1)
    else:
        rows = [_row(j) for j in js]
    info["rows"] = rows
    info["seconds"] = {"state and matrices": round(w["times"]["state"], 1), "d vectors": round(w["times"]["d"], 1),
                       "total": round(time.time() - t0, 1)}
    os.makedirs(OUT, exist_ok=True)
    name = f"{ladder}_w{omega}" + ("" if tuple(panels) == ("P0", "P1", "P2") else "_" + "".join(panels))
    with open(os.path.join(OUT, f"{name}.json"), "w") as f:
        json.dump(info, f, indent=1)
    print(f"{name}: N_P {info['N_P']}, sizes {info['sizes']}, {len(rows)} rows, largest radius "
          f"{max(float(r['rad']) for r in rows):.1e}, {info['seconds']}", flush=True)


def merge(omega, ladder):
    parts = sorted(f for f in os.listdir(OUT) if f.startswith(f"{ladder}_w{omega}_") and f.endswith(".json"))
    data = [json.load(open(os.path.join(OUT, f))) for f in parts]
    out = dict(data[0])
    out["rows"] = [r for d in data for r in d["rows"]]
    out["panels"] = [p for d in data for p in d["panels"]]
    out["parts"] = parts
    with open(os.path.join(OUT, f"{ladder}_w{omega}.json"), "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "merge":
        merge(int(a[1]), a[2])
    else:
        main(int(a[0]), a[1], int(a[2]) if len(a) > 2 else 1,
             tuple(a[3].split(",")) if len(a) > 3 else ("P0", "P1", "P2"))
