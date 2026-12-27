"""W3c (blind checker), run 97: P_ver's ³Pᵉ part of 2³P on chan_for's ³Pᵉ basis with chosen functions added (NOTES.md
section 113). Blind to the lead (section 0). Estimates on finite bases; nothing is compared with the lead's or a
published value. No integral over k for a value, no value of E_L1, no QED number.

Section 112 found that one more power on Phi's own exponent sets ("extra power") still moves P_ver's ³Pᵉ part by about
+0.084 in I1 below 1e4 on a basis that has the steep pairs' c = 2 functions and degree cap, which fixed the slow extra
steps of the ³S channel (sections 110 and 111). Section 105 found the ³Pᵉ extra step to overlap the bottom density step
(r2x -> r2xa) by 79 % and to have the shape of the second bottom step (r2xa -> r2xq). This file builds the ³Pᵉ part alone
(he_2p_ver_pe.rows_one with L = "Pe": no pole, approximate solves) on one ³Pᵉ basis per variant, as he_2p_pwf_s does for
P_pwf's ³S channel:

  base           chan_for's ³Pᵉ basis (extra 0): Phi's sets (3/5, 2) and (5/2, 5/2) to total degree omega, and the steep
                 pairs (kappa, o), o in 3/5, 2, with a <= 1, c <= 1, total degree <= omega - 1
  extraN         chan_for's ³Pᵉ basis with N extra powers on Phi's own sets (extra1 is the stored "OMEGA LADDER extra1")
  top:A,B        base plus the functions of total degree omega + 1 + extra of the one set (A, B), so that
                 top:3/5,2+top:5/2,5/2 is extra1 (as a multiset): the extra step split by set
  set:A,B@D      base plus the full set (A, B) to total degree D (default omega + extra, as Phi's own sets in ³Pᵉ)
  low:K1,K2,...  base plus chan_for's steep pairs at the exponents K1, ... (below the ladder's bottom 10), partners 3/5, 2
  partner:O      base plus chan_for's steep pairs with the partner exponent O on every rung of the ladder

Variants combine with '+', for example extra1+set:5,3/5@4. he_2p_channels.chan_for is swapped for one rows_one call and
put back afterwards (it is in rule HE2P-E3's import closure and stays unchanged; nothing in that closure imports this
file). Records go to he_2p_ver_pe_v_rows.json under "Pe OMEGA LADDER VARIANT" with "variant" and "chan": "Pe"; the
plain records of he_2p_ver_lnk_rows.json are never touched. The readers take Y_Pe = k [p_Pe - c_Pe] with each record's
own c_Pe (he_2p_ver_c2._diff) and its trapezoid over [0, 1e4] on the stored nodes.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_ver_pe_v.py build LADDER OMEGA WORKERS VARIANT
      python helium/checks/w3c/he_2p_ver_pe_v.py sizes LADDER OMEGA VARIANT [VARIANT ...]
      python helium/checks/w3c/he_2p_ver_pe_v.py proj LADDER OMEGA VARIANT [VARIANT ...]   (c_Pe alone: no H_B, fast)
      python helium/checks/w3c/he_2p_ver_pe_v.py steps [OMEGA [LADDER]]        (default 4 r2xa; the stored variants)
      python helium/checks/w3c/he_2p_ver_pe_v.py pair "KEY A" "KEY B" [...]  (keys of this file's records or of
                                                                              he_2p_ver_lnk_rows.json, A against B)
"""
import json
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

import he_2p_ver_lnk as vl  # noqa: E402  (imports he_2p_verk, which sets the paths)
import he_2p_ver_pe as vpe  # noqa: E402
import he_2p_ver_c2 as vc2  # noqa: E402
import he_2p_channels as C  # noqa: E402

OUT = os.path.join(HERE, "he_2p_ver_pe_v_rows.json")
ORIGINAL = C.chan_for
OTHERS = ("3/5", "2")


def _pair(text):
    a, b = text.split(",")
    return (Fraction(a), Fraction(b))


def parse(variant):
    """'extra1+set:5,3/5@4+low:5' -> (extra, [(kind, arg), ...])."""
    extra, adds = 0, []
    for part in variant.split("+"):
        if part == "base":
            continue
        if part.startswith("extra") and part[5:].isdigit():
            extra = int(part[5:])
        elif part.startswith("top:"):
            adds.append(("top", _pair(part[4:])))
        elif part.startswith("set:"):
            body, _, deg = part[4:].partition("@")
            adds.append(("set", (_pair(body), int(deg) if deg else None)))
        elif part.startswith("low:"):
            adds.append(("low", tuple(part[4:].split(","))))
        elif part.startswith("partner:"):
            adds.append(("partner", part[8:]))
        else:
            raise SystemExit(f"unknown variant part {part!r}")
    return extra, adds


def _key(f):
    """A ³Pᵉ function (r1 x r2)[phi(1, 2) + phi(2, 1)] and its exchange partner (b, a, c, beta, alpha) are one function."""
    al, be = Fraction(str(f.alpha)), Fraction(str(f.beta))
    return min((f.a, f.b, f.c, al, be), (f.b, f.a, f.c, be, al))


def pe_basis(p_omega, sets, extra, steep, adds, others=OTHERS):
    """chan_for's ³Pᵉ basis (the original function's, function by function) plus the added functions, in order."""
    basis = list(ORIGINAL(p_omega, sets, extra, steep=steep, others=others)["Pe"])
    top = p_omega - 1               # chan_for's steep pairs: total degree <= omega - 1, a <= 1, c <= 1
    for kind, arg in adds:
        if kind == "top":
            deg = p_omega + 1 + extra
            basis += [f for f in C.channel_basis("Pe", deg, [arg]) if f.a + f.b + f.c == deg]
        elif kind == "set":
            pair, deg = arg
            basis += C.channel_basis("Pe", p_omega + extra if deg is None else deg, [pair])
        elif kind == "low":
            for kap in arg:
                for o in others:
                    basis += [f for f in C.channel_basis("Pe", top, [(kap, o)]) if f.a <= 1 and f.c <= 1]
        else:                       # partner: one more partner exponent for every rung's steep pairs
            for kap in steep:
                basis += [f for f in C.channel_basis("Pe", top, [(kap, arg)]) if f.a <= 1 and f.c <= 1]
    keys = [_key(f) for f in basis]
    assert len(set(keys)) == len(keys), "a function appears twice"
    return basis


class OnlyPe:
    """Within the block he_2p_channels.chan_for returns {"Pe": pe_basis(...)} for this variant's additions."""

    def __init__(self, adds):
        self.adds = adds

    def __enter__(self):
        adds = self.adds

        def chan_for_pe(p_omega, sets, extra=0, steep=(), others=OTHERS):
            return {"Pe": pe_basis(p_omega, sets, extra, steep, adds, tuple(others))}
        C.chan_for = chan_for_pe
        return self

    def __exit__(self, *exc):
        C.chan_for = ORIGINAL
        return False


def key_of(omega, ladder, variant):
    return f"Pe {omega} {ladder} {variant}"


def store(key, r):
    """Add one record to OUT under a lock (two builds may finish together)."""
    import fcntl
    import tempfile
    with open(os.path.join(tempfile.gettempdir(), "he_2p_ver_pe_v_rows.lock"), "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        allr = json.load(open(OUT)) if os.path.exists(OUT) else {}
        allr[key] = r
        tmp = f"{OUT}.{os.getpid()}.tmp"
        with open(tmp, "w") as fh:
            json.dump(allr, fh, indent=1)
        os.replace(tmp, OUT)


def sizes(ladder, omega, variant):
    """(chan_for's ³Pᵉ size at the variant's extra, the variant's ³Pᵉ size); no matrices built."""
    vpe.install()
    import he_2p_pwf as pw
    extra, adds = parse(variant)
    steep = pw.LADDERS[ladder]
    old = ORIGINAL(omega, vl.vk.ver.SETS, extra, steep=steep)["Pe"]
    with OnlyPe(adds):
        new = C.chan_for(omega, vl.vk.ver.SETS, extra, steep=steep)["Pe"]
    assert C.chan_for is ORIGINAL
    return len(old), len(new)


def build(ladder, omega, workers, variant, ks=vl.KS):
    extra, adds = parse(variant)
    vpe.install()
    print(f"W3c run 97: P_ver's ³Pᵉ part of 2³P on channel ladder {ladder} at omega {omega}, variant {variant} of "
          "chan_for's ³Pᵉ basis (NOTES.md section 113). Estimates.", flush=True)
    with OnlyPe(adds):
        r = vpe.rows_one(omega, ladder, workers, "Pe", ks, extra=extra)
    assert C.chan_for is ORIGINAL
    r.update({"variant": variant, "chan": "Pe"})
    store(key_of(omega, ladder, variant), r)
    print({k: v for k, v in r.items() if k != "rows"}, flush=True)
    return r


def proj(ladder, omega, variants, prec=None):
    """The basis constant c_Pe = W_Pe b^T S^-1 b/(2N) alone, the velocity source's projection on each variant's ³Pᵉ
    basis, from the exact S and b (he_2p_channels.channel_matrices and source_matrix, as he_2p_verk.channel_data) and
    an approximate solve at he_2p_verk.PREC bits, as rows_one; no H_B matrices, so seconds instead of an hour. Returns
    {variant: (size, c_Pe)}; a projection's norm, so it cannot fall when functions are added."""
    import flint
    vpe.install()
    import he_2p_pwf as pw
    vk = vl.vk
    prec = vk.PREC if prec is None else prec
    mp.mp.dps = vk.ea.DPS
    st = vk.dp.State(omega)
    X = (st.vec.V[1], st.vec.V[2])
    N = vk.hv.vec_dot(X, X)
    xq = flint.fmpq_mat([[x] for x in st.xq])
    steep = pw.LADDERS[ladder]
    out = {}
    for variant in variants:
        extra, adds = parse(variant)
        with OnlyPe(adds):
            basis = C.chan_for(omega, vk.ver.SETS, extra, steep=steep)["Pe"]
        assert C.chan_for is ORIGINAL
        _, S = C.channel_matrices("Pe", basis)
        b = C.source_matrix("Pe", basis, st.basis, "vel") * xq
        old = flint.ctx.prec
        flint.ctx.prec = prec
        try:
            ba = flint.arb_mat(b)
            z = flint.arb_mat(S).solve(ba, algorithm="approx")
            c = flint.arb(C.WEIGHTS["Pe"]) * (ba.transpose() * z)[0, 0] / (2 * vk._a(N))
            out[variant] = (len(basis), mp.mpf(c.mid().str(30, radius=False)))
        finally:
            flint.ctx.prec = old
    return out


def exact_c(omega=4):
    """The channels' basis constants on Phi directly, with no channel basis: |Psi_0|^2 = Int (grad . Phi)^2 and
    |Psi_1|^2 = Int |r1 x r2|^2 D^2 (grad x Phi = (r1 x r2) D, D = he_2p_ver.curl_phi; |r1 x r2|^2 = he_2p_ver.C2),
    both / pi^2 like N and the channel matrices, by he_pl1_ver.integ; the check |Psi_0|^2 + |Psi_1|^2 = N <P^2>
    (sum_ij |P^i Phi^j|^2 = |P . Phi|^2 + |P x Phi|^2 by parts, <P^2> = -<Phi|lap_P Phi>/N from he_2p_pwf.a1_direct, an
    independent route); c_L = W_L |Psi_L|^2/(2N), with |Psi_2|^2 = (8/3)|Psi_0|^2 + 2|Psi_1|^2 from the weights'
    identity (1/3)|Psi_0|^2 + (1/2)|Psi_1|^2 + (1/4)|Psi_2|^2 = N <P^2>. Each basis's c_L tends to these from below."""
    vpe.install()
    import he_2p_pwf as pw
    vk = vl.vk
    mp.mp.dps = vk.ea.DPS
    vk.dp.hb.install()
    st = vk.dp.State(omega)
    X = (st.vec.V[1], st.vec.V[2])
    N = vk.hv.vec_dot(X, X)
    p2 = pw.a1_direct(st)["P2"]
    dv, cu = vk.ver.div_phi(st.vec), vk.ver.curl_phi(st.vec)
    n0 = vk.hv.integ(dv, dv)
    n1 = vk.hv.integ(cu, cu, vk.ver.C2)
    n2 = mp.mpf(8) / 3 * n0 + 2 * n1
    w = {L: mp.mpf(int(C.WEIGHTS[L].p)) / int(C.WEIGHTS[L].q) for L in ("S", "Pe", "De")}
    return {"N": N, "<P^2>": p2, "|Psi_0|^2": n0, "|Psi_1|^2": n1, "check": n0 + n1 - N * p2,
            "c": {"S": w["S"] * n0 / (2 * N), "Pe": w["Pe"] * n1 / (2 * N), "De": w["De"] * n2 / (2 * N)}}


def print_exact(omega=4):
    v = exact_c(omega)
    mp.mp.dps = 30
    print(f"W3c run 97: the channels' basis constants c_L = W_L |Psi_L|^2/(2N) on Phi directly at omega {omega} (no "
          "channel basis; NOTES.md section 113). Exact integrals of the finite Phi, evaluated at he_2p_ea.DPS digits.",
          flush=True)
    print(f"  N {mp.nstr(v['N'], 25)}, <P^2> {mp.nstr(v['<P^2>'], 25)}; |Psi_0|^2 {mp.nstr(v['|Psi_0|^2'], 25)}, "
          f"|Psi_1|^2 {mp.nstr(v['|Psi_1|^2'], 25)}; check |Psi_0|^2 + |Psi_1|^2 - N <P^2> = {mp.nstr(v['check'], 5)}",
          flush=True)
    print("  " + ", ".join(f"c_{L} {mp.nstr(c, 25)}" for L, c in v["c"].items())
          + f"; sum - <P^2>/2 = {mp.nstr(sum(v['c'].values()) - v['<P^2>'] / 2, 5)}", flush=True)
    return v


STEPS = (("4 r2xa", "4 r2x"), ("4 r2xa extra1", "4 r2x extra1"), ("4 r2x extra1", "4 r2x"),
         ("4 r2xa extra1", "4 r2xa"), ("4 r2xq", "4 r2xa"), ("4 halfx", "4 r2x"), ("4 r2xlo", "4 r2x"),
         ("4 r2xx", "4 r2x"), ("4 r2xxa", "4 r2xa"), ("Pe 4 r2xa cap+1 cmax2", "4 r2xa"),
         ("Pe 4 r2xa extra1 cap+1 cmax2", "4 r2xa extra1"), ("Pe 4 r2xa extra1 cap+1 cmax2", "Pe 4 r2xa cap+1 cmax2"))


STEPS_S = (("4 r2xa", "4 r2x"), ("4 r2x extra1", "4 r2x"), ("4 r2xa extra1", "4 r2xa"),
           ("4 r2xa extra2", "4 r2xa extra1"), ("4 r2xq", "4 r2xa"), ("4 r2xql", "4 r2xq"),
           ("4 r2xa cap+0 cmax2", "4 r2xa"), ("4 r2xa extra1 cap+0 cmax2", "4 r2xa extra1"),
           ("4 r2xa cap+1 cmax2", "4 r2xa cap+0 cmax2"), ("4 r2xa extra1 cap+1 cmax2", "4 r2xa cap+1 cmax2"))


def all_records(L="Pe"):
    """Every stored record with channel L of he_2p_ver_lnk_rows.json, he_2p_ver_c2_rows.json and this file's OUT
    (their keys do not collide)."""
    out = {}
    for path in (vl.OUT, vc2.OUT, OUT):
        if os.path.exists(path):
            for k, r in json.load(open(path)).items():
                if L in r.get("c_L", {}):
                    assert k not in out, k
                    out[k] = r
    return out


def gaps(omega=4, steps=STEPS, kmax=10000, L="Pe"):
    """The basis gap g = c_L(Phi) - c_L(basis) of every stored record of channel L (³Pᵉ, or ³S) at this omega
    (exact_c's c_L), and for each step (A, B): the change of P_ver's L part in I1 below kmax (the trapezoid of the
    change of Y_L, as `pair`), the change of c_L and their ratio K = Delta I1 / Delta c_L."""
    ex = exact_c(omega)["c"][L]
    mp.mp.dps = 30
    recs = {k: r for k, r in all_records(L).items() if r["omega"] == omega}
    g = {k: (r["sizes"][L], ex - mp.mpf(r["c_L"][L])) for k, r in recs.items()}
    st = []
    for a, b in steps:
        if a in recs and b in recs:
            ra, rb = recs[a], recs[b]
            assert ra["E"] == rb["E"] and ra["<P^2>"] == rb["<P^2>"] and ra["<H_B>"] == rb["<H_B>"], (a, b)
            _, i = vc2._diff(ra, rb, L, kmax)
            dc = mp.mpf(ra["c_L"][L]) - mp.mpf(rb["c_L"][L])
            st.append((a, b, i, dc, i / dc if dc else None))
    return ex, g, st


def print_gaps(omega=4, extra_steps=(), L="Pe"):
    ex, g, st = gaps(omega, (STEPS if L == "Pe" else STEPS_S) + tuple(extra_steps), L=L)
    print(f"W3c run 97: P_ver's {L} part of 2³P at omega {omega}: each stored basis's gap c_{L}(Phi) - c_{L}(basis) "
          f"(c_{L}(Phi) = {mp.nstr(ex, 22)} by exact_c), and per step the change of I1 below 1e4 (trapezoid of the change "
          f"of Y_{L}), the change of c_{L} and K = Delta I1 / Delta c_{L} (NOTES.md section 113). Estimates on finite "
          "bases.", flush=True)
    for k, (n, gap) in sorted(g.items(), key=lambda t: -t[1][1]):
        print(f"  {k} ({n} functions): gap {mp.nstr(gap, 5)}", flush=True)
    for a, b, i, dc, K in st:
        print(f"  step {b} -> {a}: Delta I1 {mp.nstr(i, 5)}, Delta c_{L} {mp.nstr(dc, 5)}, K "
              f"{mp.nstr(K, 4) if K is not None else '-'}", flush=True)


def print_proj(ladder, omega, variants):
    """One variant at a time (printed as it is done), with its gap to exact_c's c_Pe."""
    ex = exact_c(omega)["c"]["Pe"]
    print(f"W3c run 97: the ³Pᵉ velocity source's projection c_Pe = W_Pe b^T S^-1 b/(2N) on variants of chan_for's ³Pᵉ "
          f"basis at omega {omega} on {ladder} (no H_B matrices), and its gap to c_Pe(Phi) = {mp.nstr(ex, 22)} "
          "(exact_c) (NOTES.md section 113). Estimates on finite bases.", flush=True)
    for variant in variants:
        n, c = proj(ladder, omega, [variant])[variant]
        mp.mp.dps = 30
        print(f"  {variant}: {n} functions, c_Pe {mp.nstr(c, 20)}, gap {mp.nstr(ex - c, 5)}", flush=True)


def _records():
    mine = json.load(open(OUT)) if os.path.exists(OUT) else {}
    plain = json.load(open(vl.OUT))
    return mine, plain


def pair(a, b, kmax=10000):
    """Record a against record b (keys of OUT, else of he_2p_ver_lnk_rows.json), same Phi (asserted): (points (k, change
    of Y_Pe) at k >= 10, trapezoid over [0, kmax], ³Pᵉ sizes (b, a))."""
    mp.mp.dps = 30
    mine, plain = _records()
    ra, rb = (mine[x] if x in mine else plain[x] for x in (a, b))
    assert ra["E"] == rb["E"] and ra["<P^2>"] == rb["<P^2>"] and ra["<H_B>"] == rb["<H_B>"], (a, b)
    pts, i = vc2._diff(ra, rb, "Pe", kmax)
    return [(k, y) for k, y in pts if k >= 10], i, (rb["sizes"]["Pe"], ra["sizes"]["Pe"])


def plain_key(omega, ladder, extra=0):
    return f"{omega} {ladder}" + (f" extra{extra}" if extra else "")


def steps(omega=4, ladder="r2xa", kmax=10000):
    """Each stored variant against chan_for's record of the same extra ("add"), and where a variant V and extraN+V are
    both stored (V at extra N - 1), the extra step on V's basis against the plain extra step ("extra")."""
    mine, plain = _records()
    out = {"add": {}, "extra": {}}
    for key, r in mine.items():
        if r["omega"] != omega or not key.startswith(f"Pe {omega} {ladder} "):
            continue
        variant = r["variant"]
        n, adds = parse(variant)
        pk = plain_key(omega, ladder, n)
        if pk in plain and "Pe" in plain[pk]["c_L"]:
            pts, i, sz = pair(key, pk, kmax)
            out["add"][key] = {"against": pk, "points": pts, "integral": i, "sizes": sz}
        if n:
            rest = [p for p in variant.split("+") if not (p.startswith("extra") and p[5:].isdigit())]
            lower = key_of(omega, ladder, "+".join(([f"extra{n - 1}"] if n > 1 else []) + rest) or "base")
            pb = plain_key(omega, ladder, n - 1)
            if lower in mine and pb in plain and pk in plain:
                pts_e, i_e, sz_e = pair(key, lower, kmax)
                pts_p, i_p, _ = pair(pk, pb, kmax)
                pp = dict(pts_p)
                out["extra"][key] = {"against": lower, "integral": i_e, "plain integral": i_p, "ratio": i_e / i_p,
                                     "sizes": sz_e,
                                     "points": [(k, y, y / pp[k] if pp.get(k) else None) for k, y in pts_e]}
    return out


def print_steps(omega=4, ladder="r2xa"):
    v = steps(omega, ladder)
    print(f"W3c run 97: P_ver's ³Pᵉ part of 2³P at omega {omega} on {ladder}: variants of chan_for's ³Pᵉ basis against "
          "it at the same extra and Phi; Y_Pe = k [p_Pe - c_Pe] with each record's own c_Pe; integrals by the trapezoid "
          "on the stored nodes over [0, 1e4] (NOTES.md section 113). Estimates on finite bases.", flush=True)
    for key, d in v["add"].items():
        print(f"  {key} against {d['against']} (³Pᵉ {d['sizes'][0]} -> {d['sizes'][1]}): over [0, 1e4] "
              f"{mp.nstr(d['integral'], 5)}; change of Y_Pe at k = "
              + "; ".join(f"{mp.nstr(k, 6)}: {mp.nstr(y, 4)}" for k, y in d["points"]), flush=True)
    for key, d in v["extra"].items():
        print(f"  extra step {d['against']} -> {key} (³Pᵉ {d['sizes'][0]} -> {d['sizes'][1]}): over [0, 1e4] "
              f"{mp.nstr(d['integral'], 5)}, plain extra step {mp.nstr(d['plain integral'], 5)}, ratio "
              f"{mp.nstr(d['ratio'], 4)}; per node (change, ratio to plain): "
              + "; ".join(f"{mp.nstr(k, 6)}: {mp.nstr(y, 4)} ({mp.nstr(q, 3) if q is not None else '-'})"
                          for k, y, q in d["points"]), flush=True)


def print_pairs(wanted):
    print("W3c run 97: P_ver's ³Pᵉ part of 2³P: chosen pairs of stored records, A against B; Y_Pe = k [p_Pe - c_Pe] with "
          "each record's own c_Pe; trapezoid over [0, 1e4] on the stored nodes (NOTES.md section 113). Estimates on "
          "finite bases.", flush=True)
    for a, b in wanted:
        pts, i, sz = pair(a, b)
        print(f"  {a} against {b} (³Pᵉ {sz[0]} -> {sz[1]}): over [0, 1e4] {mp.nstr(i, 5)}; change of Y_Pe at k = "
              + "; ".join(f"{mp.nstr(k, 6)}: {mp.nstr(y, 4)}" for k, y in pts), flush=True)


def main(argv):
    if argv and argv[0] == "build":
        build(argv[1], int(argv[2]), int(argv[3]), argv[4])
        return
    if argv and argv[0] == "sizes":
        for variant in argv[3:]:
            print(variant, sizes(argv[1], int(argv[2]), variant))
        return
    if argv and argv[0] == "pair":
        print_pairs(list(zip(argv[1::2], argv[2::2])))
        return
    if argv and argv[0] == "proj":
        print_proj(argv[1], int(argv[2]), argv[3:])
        return
    if argv and argv[0] == "exact":
        print_exact(int(argv[1]) if len(argv) > 1 else 4)
        return
    if argv and argv[0] in ("gaps", "gapsS"):
        print_gaps(4, list(zip(argv[1::2], argv[2::2])), "Pe" if argv[0] == "gaps" else "S")
        return
    if not argv or argv[0] == "steps":
        print_steps(int(argv[1]) if len(argv) > 1 else 4, argv[2] if len(argv) > 2 else "r2xa")
        return
    raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
