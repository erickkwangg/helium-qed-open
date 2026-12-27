"""W3c (blind checker), run 95: P_ver's ³S part of 2³P with the channels' steep pairs given r12's power c <= 2 (NOTES.md
section 111). Blind to the lead (section 0). Estimates on finite bases; nothing is compared with the lead's or a
published value. No integral over k for a value, no value of E_L1, no QED number.

Section 110 found that P_pwf's slow extra-power steps below k = 1e4 chase one missing kind of function: the ³S channel's
steep pairs (kappa, o) have r12's power c <= 1 only (he_2p_channels.chan_for), and adding c = 2 (three functions per
pair at omega 4) moves P_pwf's ³S part by about -1.6 in I1 below 1e4, after which each extra power moves it about ten
times less. P_ver's ³S part is built on the same channel basis (he_2p_verk.channel_data calls chan_for), so the same
functions may move it too; section 104 found its extra step at omega 4 on r2xa (+0.085 in the same integral) about a
tenth of P_pwf's and of the other sign.

`build` puts he_2p_pwf_cap.chan_for_cap (chan_for with the steep pairs' limits raised: total degree <= omega - 1 + RAISE,
a <= AMAX, c <= CMAX; at RAISE 0, AMAX 1, CMAX 1 it is chan_for function by function, tests/test_w3c_2p_pwf_cap.py) in
place of he_2p_channels.chan_for for one he_2p_ver_lnk.rows call with channels ("S",) (he_2p_ver_pe's `srows` route,
the 2³S state refined by he_2p_pk_approx.refine) and puts the original back. chan_for is in rule HE2P-E3's import
closure and stays unchanged. Records go to their own file, he_2p_ver_c2_rows.json, under he_2p_ver_lnk's keys plus
he_2p_pwf_cap's suffixes (" cap+RAISE", " amaxA", " cmaxC"), so the plain records of he_2p_ver_lnk_rows.json are never
touched. Default limits: RAISE 0, AMAX 1, CMAX 2 (section 110's c = 2 step).

`step` reads each stored record against the plain record of the same omega, ladder and extra in he_2p_ver_lnk_rows.json
(same Phi: E, <P^2> and <H_B> asserted equal): the change of Y_S = k [p_S - c_S] (each record's own c_S, as
he_2p_ver_pe.step) at the nodes k >= 10 and its trapezoid over [0, 1e4] (he_2p_lnk_refit.trapezoid, as
he_2p_ver_pe.step); and, where both extra 0 and extraN are stored with the same limits, the extra step on the enriched
basis against the plain extra step (he_2p_ver_pe.extra_step's records).

Run 96 (NOTES.md section 112): the word chan=Pe builds P_ver's ³Pᵉ part instead (he_2p_ver_pe.rows_one with L = "Pe",
no pole) under the same swap, stored under "Pe " + key_of's key; `step` reads such records against the plain record's
³Pᵉ entry (Y_Pe = k [p_Pe - c_Pe]) under "add Pe" and "extra Pe", leaving the ³S entries as they were; `pair` takes
the channel from the records.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_ver_c2.py build LADDER OMEGA WORKERS [extraN] [raise=R] [amax=A] [cmax=C] [chan=Pe]
      python helium/checks/w3c/he_2p_ver_c2.py sizes LADDER OMEGA [extraN] [raise=R] [amax=A] [cmax=C] [chan=Pe]
      python helium/checks/w3c/he_2p_ver_c2.py step [OMEGA [LADDER]]           (default 4 r2xa)
      python helium/checks/w3c/he_2p_ver_c2.py pair "KEY A" "KEY B" [...]     (record A against record B)
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

import he_2p_ver_lnk as vl  # noqa: E402  (imports he_2p_verk, which sets the paths)
import he_2p_ver_pe as vpe  # noqa: E402
import he_2p_pwf_cap as cap  # noqa: E402
import he_2p_channels as C  # noqa: E402

OUT = os.path.join(HERE, "he_2p_ver_c2_rows.json")
ORIGINAL = C.chan_for


def words_of(words):
    """extraN, raise=R, amax=A and cmax=C (defaults 0, 0, 1, 2)."""
    extra = next((int(w[5:]) for w in words if w.startswith("extra") and w[5:].isdigit()), 0)
    raise_ = next((int(w[6:]) for w in words if w.startswith("raise=")), 0)
    amax = next((int(w[5:]) for w in words if w.startswith("amax=")), 1)
    cmax = next((int(w[5:]) for w in words if w.startswith("cmax=")), 2)
    return extra, raise_, amax, cmax


def chan_of(words):
    """Run 96: the channel built, chan=Pe or chan=S (default S)."""
    chan = next((w[5:] for w in words if w.startswith("chan=")), "S")
    if chan not in ("S", "Pe"):
        raise SystemExit(f"chan={chan}: only S and Pe")
    return chan


def key_of(omega, ladder, extra=0, raise_=0, amax=1, cmax=2, chan="S"):
    return (("Pe " if chan == "Pe" else "") + f"{omega} {ladder}" + (f" extra{extra}" if extra else "")
            + f" cap+{raise_}" + (f" amax{amax}" if amax != 1 else "") + (f" cmax{cmax}" if cmax != 1 else ""))


def plain_key(omega, ladder, extra=0):
    return f"{omega} {ladder}" + (f" extra{extra}" if extra else "")


def store(key, r):
    """Add one record to OUT under a lock (two builds may finish together)."""
    import fcntl
    import tempfile
    with open(os.path.join(tempfile.gettempdir(), "he_2p_ver_c2_rows.lock"), "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        allr = json.load(open(OUT)) if os.path.exists(OUT) else {}
        allr[key] = r
        tmp = f"{OUT}.{os.getpid()}.tmp"
        with open(tmp, "w") as fh:
            json.dump(allr, fh, indent=1)
        os.replace(tmp, OUT)


def sizes(ladder, omega, extra=0, raise_=0, amax=1, cmax=2, chan="S"):
    """The ³S (run 96: or ³Pᵉ) channel's size on chan_for and on chan_for_cap at these limits (no matrices built)."""
    vpe.install()
    import he_2p_pwf as pw
    steep = pw.LADDERS[ladder]
    old = C.chan_for(omega, vk_sets(), extra, steep=steep)[chan]
    with cap.Swapped(raise_, amax, cmax):
        new = C.chan_for(omega, vk_sets(), extra, steep=steep)[chan]
    assert C.chan_for is ORIGINAL
    return len(old), len(new)


def vk_sets():
    return vl.vk.ver.SETS


def build(ladder, omega, workers, words=(), ks=vl.KS):
    extra, raise_, amax, cmax = words_of(words)
    if chan_of(words) == "Pe":
        return build_pe(ladder, omega, workers, extra, raise_, amax, cmax, ks)
    vpe.install()
    print(f"W3c run 95: P_ver's ³S part of 2³P on channel ladder {ladder} at omega {omega}, the steep pairs' total degree "
          f"<= omega - 1 + {raise_}, a <= {amax}, c <= {cmax} (he_2p_pwf_cap.chan_for_cap), {extra} extra powers on "
          "Phi's own sets, the 2³S state refined by approximate solves (NOTES.md section 111). Estimates.", flush=True)
    with cap.Swapped(raise_, amax, cmax):
        r = vl.rows(omega, ladder, workers, channels=("S",), ks=ks, approx_s=True, extra=extra)
    assert C.chan_for is ORIGINAL
    r.update({"raise": raise_, "amax": amax, "cmax": cmax, "S approx": True})
    store(key_of(omega, ladder, extra, raise_, amax, cmax), r)
    print({k: v for k, v in r.items() if k != "rows"}, flush=True)
    return r


def build_pe(ladder, omega, workers, extra=0, raise_=0, amax=1, cmax=2, ks=vl.KS):
    """Run 96: P_ver's ³Pᵉ part (he_2p_ver_pe.rows_one, L = "Pe": no pole, approximate solves) on chan_for_cap's ³Pᵉ
    basis at these limits, stored under "Pe " + key_of's key with "chan": "Pe"."""
    vpe.install()
    print(f"W3c run 96: P_ver's ³Pᵉ part of 2³P on channel ladder {ladder} at omega {omega}, the steep pairs' total "
          f"degree <= omega - 1 + {raise_}, a <= {amax}, c <= {cmax} (he_2p_pwf_cap.chan_for_cap), {extra} extra powers on "
          "Phi's own sets (NOTES.md section 112). Estimates.", flush=True)
    with cap.Swapped(raise_, amax, cmax):
        r = vpe.rows_one(omega, ladder, workers, "Pe", ks, extra=extra)
    assert C.chan_for is ORIGINAL
    r.update({"raise": raise_, "amax": amax, "cmax": cmax, "chan": "Pe"})
    store(key_of(omega, ladder, extra, raise_, amax, cmax, "Pe"), r)
    print({k: v for k, v in r.items() if k != "rows"}, flush=True)
    return r


def _diff(ra, rb, L="S", kmax=10000):
    """(points (k, change of Y_L) at the common nodes, trapezoid over [0, kmax]) for record ra against rb, each with its
    own c_L (he_2p_ver_pe.step's formula on two records)."""
    import he_2p_lnk_refit as rf
    ca, cb = mp.mpf(ra["c_L"][L]), mp.mpf(rb["c_L"][L])
    bk = {e["k"]: e for e in rb["rows"]}
    pts = [(mp.mpf(e["k"]), mp.mpf(e["k"]) * ((mp.mpf(e[L]) - ca) - (mp.mpf(bk[e["k"]][L]) - cb)))
           for e in ra["rows"] if L in e and e["k"] in bk and L in bk[e["k"]]]
    return pts, rf.trapezoid([(k, y) for k, y in pts if k <= kmax])


def step(omega=4, ladder="r2xa", kmax=10000):
    """Each record of OUT on this omega and ladder against the plain record of the same extra (he_2p_ver_lnk_rows.json),
    and the extra steps on both bases where stored. Returns {"add": {key: ...}, "extra": {key: ...}}."""
    mp.mp.dps = 30
    mine = json.load(open(OUT)) if os.path.exists(OUT) else {}
    plain = json.load(open(vl.OUT))
    out = {"add": {}, "extra": {}, "add Pe": {}, "extra Pe": {}}
    for key, r in mine.items():
        if r["omega"] != omega or r["ladder"] != ladder:
            continue
        if r.get("chan", "S") == "Pe":          # run 96: the ³Pᵉ part, read by step_pe
            step_pe(out, key, r, mine, plain, omega, ladder, kmax)
            continue
        n = r.get("extra") or 0
        b = plain.get(plain_key(omega, ladder, n))
        if b is None or "S" not in b["c_L"]:
            continue
        assert r["E"] == b["E"] and r["<P^2>"] == b["<P^2>"] and r["<H_B>"] == b["<H_B>"], f"another Phi: {key}"
        pts, i = _diff(r, b, "S", kmax)
        out["add"][key] = {"against": plain_key(omega, ladder, n), "sizes": (b["sizes"]["S"], r["sizes"]["S"]),
                           "c_S": (mp.mpf(b["c_L"]["S"]), mp.mpf(r["c_L"]["S"])),
                           "k0": (mp.mpf(b["k0"]), mp.mpf(r["k0"])),
                           "alpha": (mp.mpf(b["alpha W_S/N"]), mp.mpf(r["alpha W_S/N"])),
                           "beta": (mp.mpf(b["beta W_S/N"]), mp.mpf(r["beta W_S/N"])),
                           "points": [(k, y) for k, y in pts if k >= 10], "integral": i}
        if n:
            lower = key_of(omega, ladder, n - 1, r["raise"], r["amax"], r["cmax"])
            pb, pa = plain.get(plain_key(omega, ladder, n - 1)), b
            if lower in mine and pb is not None and "S" in pb["c_L"]:
                pts_e, i_e = _diff(r, mine[lower], "S", kmax)
                pts_p, i_p = _diff(pa, pb, "S", kmax)
                pp = dict(pts_p)
                out["extra"][key] = {"against": lower, "integral": i_e, "plain integral": i_p, "ratio": i_e / i_p,
                                     "points": [(k, y, y / pp[k] if pp.get(k) else None) for k, y in pts_e if k >= 10]}
    return out


def step_pe(out, key, r, mine, plain, omega, ladder, kmax):
    """Run 96: a ³Pᵉ record against the plain record's ³Pᵉ entry of the same extra (same Phi, asserted), into
    out["add Pe"], and the extra step on the enriched basis against the plain one into out["extra Pe"]."""
    n = r.get("extra") or 0
    b = plain.get(plain_key(omega, ladder, n))
    if b is None or "Pe" not in b["c_L"]:
        return
    assert r["E"] == b["E"] and r["<P^2>"] == b["<P^2>"] and r["<H_B>"] == b["<H_B>"], f"another Phi: {key}"
    pts, i = _diff(r, b, "Pe", kmax)
    out["add Pe"][key] = {"against": plain_key(omega, ladder, n), "sizes": (b["sizes"]["Pe"], r["sizes"]["Pe"]),
                          "c_Pe": (mp.mpf(b["c_L"]["Pe"]), mp.mpf(r["c_L"]["Pe"])),
                          "points": [(k, y) for k, y in pts if k >= 10], "integral": i}
    if n:
        lower = key_of(omega, ladder, n - 1, r["raise"], r["amax"], r["cmax"], "Pe")
        pb = plain.get(plain_key(omega, ladder, n - 1))
        if lower in mine and pb is not None and "Pe" in pb["c_L"]:
            pts_e, i_e = _diff(r, mine[lower], "Pe", kmax)
            pts_p, i_p = _diff(b, pb, "Pe", kmax)
            pp = dict(pts_p)
            out["extra Pe"][key] = {"against": lower, "integral": i_e, "plain integral": i_p, "ratio": i_e / i_p,
                                    "points": [(k, y, y / pp[k] if pp.get(k) else None) for k, y in pts_e if k >= 10]}


def print_step(omega=4, ladder="r2xa"):
    v = step(omega, ladder)
    print(f"W3c run 95: P_ver's ³S part of 2³P at omega {omega} on {ladder}: the steep pairs' enlarged limits against "
          "chan_for's basis at the same extra and Phi; Y_S = k [p_S - c_S] with each record's own c_S; integrals by the "
          "trapezoid on the stored nodes over [0, 1e4] (NOTES.md section 111). Estimates on finite bases.", flush=True)
    for key, d in v["add"].items():
        print(f"  {key} against {d['against']}: ³S sizes {d['sizes'][0]} -> {d['sizes'][1]}; c_S change "
              f"{mp.nstr(d['c_S'][1] - d['c_S'][0], 4)}; k0 change {mp.nstr(d['k0'][1] - d['k0'][0], 4)}; alpha W_S/N "
              f"change {mp.nstr(d['alpha'][1] - d['alpha'][0], 4)}, beta W_S/N change "
              f"{mp.nstr(d['beta'][1] - d['beta'][0], 4)}", flush=True)
        print(f"    over [0, 1e4]: {mp.nstr(d['integral'], 5)}; change of Y_S at k = "
              + "; ".join(f"{mp.nstr(k, 6)}: {mp.nstr(y, 4)}" for k, y in d["points"]), flush=True)
    for part in ("extra", "extra Pe"):
        for key, d in v[part].items():
            print(f"  extra step {d['against']} -> {key}: over [0, 1e4] {mp.nstr(d['integral'], 5)}, plain extra step "
                  f"{mp.nstr(d['plain integral'], 5)}, ratio {mp.nstr(d['ratio'], 4)}; per node (change, ratio to "
                  "plain): " + "; ".join(f"{mp.nstr(k, 6)}: {mp.nstr(y, 4)} ({mp.nstr(q, 3) if q is not None else '-'})"
                                         for k, y, q in d["points"]), flush=True)
    for key, d in v["add Pe"].items():       # run 96
        print(f"  {key} against {d['against']} (³Pᵉ part, Y_Pe = k [p_Pe - c_Pe]): ³Pᵉ sizes {d['sizes'][0]} -> "
              f"{d['sizes'][1]}; c_Pe change {mp.nstr(d['c_Pe'][1] - d['c_Pe'][0], 4)}", flush=True)
        print(f"    over [0, 1e4]: {mp.nstr(d['integral'], 5)}; change of Y_Pe at k = "
              + "; ".join(f"{mp.nstr(k, 6)}: {mp.nstr(y, 4)}" for k, y in d["points"]), flush=True)


def pair(a, b, kmax=10000):
    """Run 95, after the first push: record a against record b (keys of OUT, or of he_2p_ver_lnk_rows.json where OUT has
    no such key), at the same Phi (asserted): (points (k, change of Y_S) at k >= 10, trapezoid over [0, kmax], sizes)."""
    mp.mp.dps = 30
    mine = json.load(open(OUT)) if os.path.exists(OUT) else {}
    plain = json.load(open(vl.OUT))
    ra, rb = (mine[x] if x in mine else plain[x] for x in (a, b))
    assert ra["E"] == rb["E"] and ra["<P^2>"] == rb["<P^2>"] and ra["<H_B>"] == rb["<H_B>"], (a, b)
    L = ra.get("chan") or rb.get("chan") or "S"       # run 96: a ³Pᵉ record makes it the ³Pᵉ part
    pts, i = _diff(ra, rb, L, kmax)
    return [(k, y) for k, y in pts if k >= 10], i, (rb["sizes"][L], ra["sizes"][L])


def print_pairs(wanted):
    print("W3c run 95: P_ver's ³S part of 2³P: chosen pairs of stored records, A against B; Y_S = k [p_S - c_S] with each "
          "record's own c_S; trapezoid over [0, 1e4] on the stored nodes (NOTES.md section 111). Estimates on finite "
          "bases.", flush=True)
    mine = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for a, b in wanted:
        pts, i, sz = pair(a, b)
        L = next((mine[x]["chan"] for x in (a, b) if x in mine and mine[x].get("chan")), "S")    # run 96, as pair
        lab = {"S": "³S", "Pe": "³Pᵉ"}[L]
        print(f"  {a} against {b} ({lab} {sz[0]} -> {sz[1]}): over [0, 1e4] {mp.nstr(i, 5)}; change of Y_{L} at k = "
              + "; ".join(f"{mp.nstr(k, 6)}: {mp.nstr(y, 4)}" for k, y in pts), flush=True)


def main(argv):
    if argv and argv[0] == "pair":
        print_pairs(list(zip(argv[1::2], argv[2::2])))
        return
    if argv and argv[0] == "build":
        build(argv[1], int(argv[2]), int(argv[3]), argv[4:])
        return
    if argv and argv[0] == "sizes":
        extra, raise_, amax, cmax = words_of(argv[3:])
        print(sizes(argv[1], int(argv[2]), extra, raise_, amax, cmax, chan_of(argv[3:])))
        return
    if not argv or argv[0] == "step":
        print_step(int(argv[1]) if len(argv) > 1 else 4, argv[2] if len(argv) > 2 else "r2xa")
        return
    raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
