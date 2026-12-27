"""W3c (blind checker), run 100: the added sets of P_ver's ³Pᵉ and ³Dᵉ bases for 2³P, step by step (NOTES.md section
116). Blind to the lead (section 0). Estimates on finite bases; nothing is compared with the lead's or a published value.
No integral over k for a value, no value of E_L1, no QED number.

Why. Run 99 (section 115) proposed for rule HE2P-E1 P_ver's ³Pᵉ basis chan_for's plus the sets (5, 3/5), (5, 2) and
(5/4, 2) to degree omega, and the ³Dᵉ basis chan_for's plus those and (5/2, 2), with the basis terms gap x A x K_below.
It built the three-set ³Pᵉ basis at omega 4 (one step of +0.00109 below 1e4 against the one-set basis) but not the
two-set basis, so the two added sets' steps were not seen apart; and ³Dᵉ's second piece (what the sets beyond (5, 3/5)
fill there) had no build, so its K and kind were a guess.

This file reads the records of `he_2p_ver_pe_tail.py build` and `build_de` (he_2p_ver_pe_tail_rows.json), run 97's
(he_2p_ver_pe_v_rows.json) and the plain ladders' (he_2p_ver_lnk_rows.json), and puts each step of a sequence through
he_2p_ver_pe_tail.step_table: Delta g (the gap's fall), K below 1e4, K on [1e4, 1e5], Delta Y's growth, and the fitted
tail's change under rule HE-E1's estimator (on G(12) where both records have its nodes, else the 16-node proxy).

  pe4   P_ver's ³Pᵉ part at omega 4 on r2xa: r2xa -> set:5,3/5@4 -> +set:5,2@4 -> +set:5/4,2@4 (records of runs 89, 97,
        100 and 99), and the residual the three-set basis leaves, from the last step's K per Delta g.
  de2   P_ver's ³Dᵉ part at omega 2 on r2x: r2x -> set:5,3/5@2 -> +set:5,2@2+set:5/4,2@2+set:5/2,2@2 (records of runs
        83, 99 and 100), against the same steps in ³Pᵉ where stored; and the second piece split by the set (5/4, 2)
        (set:5,3/5@2 -> +set:5/4,2@2 -> all four sets) once that record exists.

Nothing imports this file but its test, so it is not in rule HE2P-E3's import closure; no existing file changes.

Run:  python helium/checks/w3c/he_2p_ver_sets.py [pe4|de2]
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

import he_2p_ver_pe_tail as t  # noqa: E402

# c_L(Phi), the channels' exact basis constants on Phi (he_2p_ver_pe_v.exact_c; NOTES.md sections 113 and 115)
C_PHI = {("Pe", 4): "0.70144234732247260575", ("De", 4): "1.1452947002906001399",
         ("Pe", 2): "0.701266219597366887", ("De", 2): "1.146161821399981748"}

SET1, SET2, SET3 = "set:5,3/5@4", "set:5,3/5@4+set:5,2@4", "set:5,3/5@4+set:5,2@4+set:5/4,2@4"
PE4 = ("4 r2xa", f"Pe 4 r2xa {SET1}", f"Pe 4 r2xa {SET2} G12", f"Pe 4 r2xa {SET3} G12")
DSET1, DSET4 = "set:5,3/5@2", "set:5,3/5@2+set:5,2@2+set:5/4,2@2+set:5/2,2@2"
DE2 = ("2 r2x", f"De 2 r2x {DSET1} G12", f"De 2 r2x {DSET4} G12")
# after the first push: the second piece split, set:5,3/5@2 -> + (5/4, 2) -> all four sets
DSET2 = "set:5,3/5@2+set:5/4,2@2"
DE2B = (DE2[1], f"De 2 r2x {DSET2} G12", DE2[2])
# the ³Pᵉ steps at omega 2 that match DE2's first step (for the kind of each piece)
PE2_MATCH = (("2 r2x", f"Pe 2 r2x {DSET1} G12"),)


def records():
    """Every stored record of the three files, by key (the same key is never in two of them)."""
    import he_2p_ver_pe_v as vpv
    out = {}
    for fn in (t.vl.OUT, vpv.OUT, t.OUT):
        if os.path.exists(fn):
            d = json.load(open(fn))
            assert not set(d) & set(out), fn
            out.update(d)
    return out


def gap(r, L, omega):
    return mp.mpf(C_PHI[(L, omega)]) - mp.mpf(r["c_L"][L])


def step(ra, rb, L):
    dy, dg = t._dy(ra, rb, L)
    return t.step_table(dy, dg, set(t.g12()) <= set(dy))


def sequence(seq, L, omega, extra=()):
    """The consecutive steps of seq (record keys) and first -> last, plus `extra` pairs, where both records exist."""
    mp.mp.dps = 40
    allr = records()
    have = [k for k in seq if k in allr and L in allr[k]["c_L"]]
    pairs = list(zip(have, have[1:])) + ([(have[0], have[-1])] if len(have) > 2 else []) + list(extra)
    gaps = {k: gap(allr[k], L, omega) for k in have}
    steps = {(a, b): step(allr[a], allr[b], L) for a, b in pairs if a in allr and b in allr}
    return {"have": have, "gaps": gaps, "sizes": {k: allr[k]["sizes"][L] for k in have}, "steps": steps}


def below(d):
    return d["g12"] if "g12" in d else d["trap16"]


def residual(seq_out, last):
    """What the last basis leaves, by the last step's K's: K_below x gap, and with each tail form and window (G(12)'s
    estimator where the last step has it, else the proxy) K_total x gap."""
    (a, b), d = last, seq_out["steps"][last]
    g = seq_out["gaps"][b]
    out = {"gap": g, "K below": below(d) / d["dg"], "below": below(d) / d["dg"] * g}
    kind = "g12" if "g12" in d else "proxy"
    for win in t.WINDOWS:
        for form in t.FORMS:
            if (kind, win, form) in d:
                out[(win, form)] = (below(d) + d[(kind, win, form)]) / d["dg"] * g
    return out


def _short(key):
    return key.replace(" G12", "")


def print_seq(title, seq_out, L):
    print(title, flush=True)
    for k in seq_out["have"]:
        print(f"  {_short(k)}: {seq_out['sizes'][k]} functions, gap {mp.nstr(seq_out['gaps'][k], 5)}", flush=True)
    for (a, b), d in seq_out["steps"].items():
        t.print_step(f"{_short(a)} -> {_short(b)}", d, have_g12=("g12" in d))
        print(f"    Delta I1 below 1e4 {mp.nstr(below(d), 5)} ({'G(12)' if 'g12' in d else 'trapezoid, 16 nodes'}; "
              f"trapezoid {mp.nstr(d['trap16'], 5)}), on [1e4, 1e5] {mp.nstr(d['above'], 5)}", flush=True)


def print_pe4():
    s = sequence(PE4, "Pe", 4, extra=((PE4[1], PE4[3]),))
    print_seq("W3c run 100: P_ver's ³Pᵉ part of 2³P at omega 4 on r2xa with the added sets one by one (NOTES.md "
              "section 116); Y_Pe = k [p_Pe - c_Pe] with each record's own c_Pe; per Delta g. Estimates on finite "
              "bases.", s, "Pe")
    last = (PE4[2], PE4[3])
    if last in s["steps"]:
        r = residual(s, last)
        print(f"  what {_short(PE4[3])} leaves, by the last step's K's: gap {mp.nstr(r['gap'], 4)}, below 1e4 "
              f"{mp.nstr(r['below'], 3)} (K {mp.nstr(r['K below'], 3)}); with the tail " + ", ".join(
                  f"{form} {win}: {mp.nstr(v, 3)}" for (win, form), v in ((k, v) for k, v in r.items()
                                                                       if isinstance(k, tuple))), flush=True)
    return s


def print_de2():
    s = sequence(DE2, "De", 2)
    print_seq("W3c run 100: P_ver's ³Dᵉ part of 2³P at omega 2 on r2x with the four sets (NOTES.md section 116); "
              "Y_De = k [p_De - c_De] with each record's own c_De; per Delta g. Estimates on finite bases.", s, "De")
    p = sequence(PE2_MATCH[0], "Pe", 2)
    print_seq("  the same first step in ³Pᵉ:", p, "Pe")
    b = sequence(DE2B, "De", 2)
    if len(b["have"]) == 3:
        print_seq("  after the first push, the second piece split by the set (5/4, 2):", b, "De")
    return s, p


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("pe4", "all"):
        print_pe4()
    if what in ("de2", "all"):
        print_de2()
