"""W3c run 112: the channel bases that rule HE2P-E1's draft (E_L1 of helium 2³P; NOTES.md section 128) proposes, sized at
omega 4 to 7 on the ladders r2x, r2xa and r2xq, and what their H_B matrix elements would cost (estimates).

Blind to the lead (NOTES.md section 0). No matrix is built, no row is made, nothing is integrated over k, and no value of
E_L1 or any QED number is formed. Only the function lists of W3c's own basis builders are counted:

  plain        he_2p_channels.chan_for(omega, SETS, extra, steep=LADDERS[ladder]) per channel (³S, ³Pᵉ, ³Dᵉ)
  cap1 c2      he_2p_pwf_cap.chan_for_cap at RAISE 1, CMAX 2 (steep pairs with c <= 2 and total degree <= omega,
               partners 3/5 and 2): section 112's ³S basis for P_pwf and P_ver (with extra1, section 117's P_ver ³S)
  Pe 3 sets    he_2p_ver_pe_v.pe_basis with set:5,3/5@w + set:5,2@w + set:5/4,2@w (section 115 item 2, 116 item 1)
  De 4 sets    he_2p_ver_pe_tail.de_basis with those and set:5/2,2@w (section 115 item 3; W3c3's `build_de` at omega 4)

The sets are taken "to degree omega" at each omega, as sections 115 and 116 wrote them at omega 4 (@4). The cost of P_ver's
build is mostly H_B's elements j >= i (sections 113 and 115), n(n + 1)/2 per channel, at 15.1 to 26.1 ms per element and
worker (section 127's three measured costs). The per-node solves and P_pwf's builds are not estimated here.

`hbcost OMEGA M SEED` times he_2p_ver.build (H_B's elements, one worker) on a random sample of M functions of the
four-set ³Dᵉ basis at OMEGA on r2xa: a build on a basis that is not the rule's, kept nowhere, with no row and no integral.
Two sample sizes with one seed share their first functions (random.sample picks one by one), so `fit_cost` splits the
time into a cost per function and one per element. That tests whether the cost per element at omega 7 is the omega 4
one, as the table assumes.

`gaps` reads the source gaps c_L(Phi) - c_L(basis) of P_ver's ³Pᵉ and ³Dᵉ channels, plain and with the draft's sets, at
omega 4 (stored outputs of runs 97 and 99: he_2p_ver_pe_v_output.txt, he_2p_ver_pe_tail_output.txt) and omega 5 (this
run's he_2p_ver_pe_v.py `proj`, he_2p_ver_pe_tail.py `projde` and `exact`, kept in he_el1p_design_gaps_output.txt),
and forms section 115's bound gap x K_below x A from them.

Run:  python helium/checks/w3c/he_el1p_design.py            (about 10 s; output he_el1p_design_output.txt)
      python helium/checks/w3c/he_el1p_design.py gaps       (under 1 s; reads stored outputs only)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_design.py hbcost OMEGA M SEED   (output
      he_el1p_design_hbcost_output.txt: omega 4 and 7, M 24 and 48, seed 112, four jobs side by side, 10 to 45 s each)
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

LADDER_NAMES = ("r2x", "r2xa", "r2xq")
OMEGAS = (4, 5, 6, 7)
COST_MS = (15.1, 26.1)       # ms per H_B element and worker: section 127's lowest and highest measured costs

# The sizes earlier sections recorded at omega 4 (the test checks that this file's builders give them).
RECORDED_W4 = {
    ("r2x", "plain extra0", "De"): 1054,     # W3c3's Do line, section 99
    ("r2xa", "plain extra0", "S"): 502,      # section 111 ("instead of 502")
    ("r2xa", "plain extra0", "De"): 1270,    # W3c3's Do line, section 99 item 1
    ("r2xa", "cap1 c2 extra0", "S"): 790,    # sections 111 and 112
    ("r2xa", "cap1 c2 extra1", "S"): 842,    # section 117 item 1
    ("r2xa", "Pe 3 sets", "Pe"): 546,        # section 115 item 2
    ("r2xa", "De 4 sets", "De"): 1550,       # section 115 item 3, W3c3's `build_de`
    ("r2xq", "plain extra0", "De"): 1702,    # section 100 item 3
}


def _sets():
    from states import STATE_SETUPS
    return STATE_SETUPS["2^3P"]["sets"]


def set_variants(omega):
    """The two set variants at this omega, in he_2p_ver_pe_v.parse's syntax."""
    pe = f"set:5,3/5@{omega}+set:5,2@{omega}+set:5/4,2@{omega}"
    return pe, pe + f"+set:5/2,2@{omega}"


def sizes(ladder, omega):
    """{(kind, channel): number of functions} for one ladder and omega; no matrices built."""
    import he_2p_channels as C
    import he_2p_pwf as pw
    import he_2p_pwf_cap as cap
    import he_2p_ver_pe as vpe
    import he_2p_ver_pe_tail as vpt
    import he_2p_ver_pe_v as vpv
    vpe.install()                   # registers r2xa, r2xq and the other dense ladders in he_2p_pwf.LADDERS
    sets = _sets()
    steep = pw.LADDERS[ladder]
    out = {}
    for extra in (0, 1):
        for L, b in C.chan_for(omega, sets, extra, steep=steep).items():
            out[(f"plain extra{extra}", L)] = len(b)
        _, new = cap.sizes(ladder, omega, 1, extra, None, 1, 2)
        for L, n in new.items():
            out[(f"cap1 c2 extra{extra}", L)] = n
    pe, de = set_variants(omega)
    out[("Pe 3 sets", "Pe")] = len(vpv.pe_basis(omega, sets, 0, steep, vpv.parse(pe)[1]))
    out[("De 4 sets", "De")] = len(vpt.de_basis(omega, sets, 0, steep, vpv.parse(de)[1]))
    assert C.chan_for is vpv.ORIGINAL
    return out


def elements(n):
    """H_B's matrix elements j >= i of an n-function channel."""
    return n * (n + 1) // 2


def worker_hours(n):
    """(low, high) worker-hours of H_B's elements at COST_MS."""
    return tuple(elements(n) * c / 1000 / 3600 for c in COST_MS)


def table(ladders=LADDER_NAMES, omegas=OMEGAS):
    return {(lad, om): sizes(lad, om) for lad in ladders for om in omegas}


def proposed(t, ladder="r2xa"):
    """The draft's P_ver bases per omega: ³S cap1 c2 extra1, ³Pᵉ 3 sets, ³Dᵉ 4 sets."""
    rows = {}
    for (lad, om), s in sorted(t.items()):
        if lad != ladder:
            continue
        rows[om] = {"S": s[("cap1 c2 extra1", "S")], "Pe": s[("Pe 3 sets", "Pe")], "De": s[("De 4 sets", "De")]}
    return rows


# Section 115's basis-term bound gap x K_below x A for P_ver's set bases at omega 4 on r2xa (in I1): the gaps of the
# three-set ³Pᵉ and four-set ³Dᵉ bases (section 115 items 2 and 3), K_below <= 1.6e6 (section 114 item 2), and A of the
# estimator: 37.6 for EFGHI on its sub-windows (section 115 item 2) and 25, the largest |A| section 119 item 1 gives for
# the EFGHI+d form (-10 for the bottom kind, -4 to -25 for the others).
GAPS_W4 = {"Pe 3 sets": 1.8e-10, "De 4 sets": 2.0e-10}
K_BELOW = 1.6e6
A_BY_FORM = {"EFGHI": 37.6, "EFGHI+d": 25.0}


def bounds():
    """{(basis, form): gap x K_below x A} in I1 (estimates)."""
    return {(b, f): g * K_BELOW * a for b, g in GAPS_W4.items() for f, a in A_BY_FORM.items()}


def main():
    t0 = time.time()
    t = table()
    print("W3c run 112: channel sizes of the bases rule HE2P-E1's draft proposes (NOTES.md section 128); function lists "
          "only, no matrix built, no row, no integral over k, no QED number. Cost estimates from section 127's measured "
          f"{COST_MS[0]} to {COST_MS[1]} ms per H_B element and worker.", flush=True)
    kinds = ("plain extra0", "plain extra1", "cap1 c2 extra0", "cap1 c2 extra1")
    for (lad, om), s in sorted(t.items()):
        parts = [f"{k}: " + "/".join(str(s[(k, L)]) for L in ("S", "Pe", "De")) for k in kinds]
        print(f"  {lad:5s} omega {om}: " + "; ".join(parts)
              + f"; Pe 3 sets {s[('Pe 3 sets', 'Pe')]}; De 4 sets {s[('De 4 sets', 'De')]}", flush=True)
    print("Recorded omega 4 sizes against these builders:", flush=True)
    for (lad, kind, L), n in RECORDED_W4.items():
        print(f"  {lad} {kind} {L}: recorded {n}, here {t[(lad, 4)][(kind, L)]}", flush=True)
    print("P_ver on r2xa, the draft's bases (³S cap1 c2 extra1, ³Pᵉ 3 sets, ³Dᵉ 4 sets): functions, H_B elements "
          "j >= i (millions), worker-hours of H_B's elements (estimates):", flush=True)
    for om, r in proposed(t).items():
        tot = [0.0, 0.0]
        cells = []
        for L in ("S", "Pe", "De"):
            lo, hi = worker_hours(r[L])
            tot[0] += lo
            tot[1] += hi
            cells.append(f"{L} {r[L]} ({elements(r[L]) / 1e6:.2f} M, {lo:.1f} to {hi:.1f} h)")
        el = sum(elements(n) for n in r.values())
        print(f"  omega {om}: " + "; ".join(cells) + f"; all three {el / 1e6:.2f} M elements, {tot[0]:.1f} to {tot[1]:.1f} "
              "worker-hours", flush=True)
    print("Section 115's basis-term bound gap x K_below x A at omega 4 on r2xa, in I1 (estimates; K_below 1.6e6):", flush=True)
    for (b, f), v in bounds().items():
        print(f"  {b}, gap {GAPS_W4[b]:.1e}, A {A_BY_FORM[f]} ({f}): {v:.4f}", flush=True)
    print(f"seconds {time.time() - t0:.1f}", flush=True)


def hbcost(omega, m, seed):
    """Seconds of he_2p_ver.build(sample, 1, L="De") on m random functions (seed) of the four-set ³Dᵉ basis at omega on
    r2xa; returns (basis size, elements, seconds)."""
    import random
    import he_2p_pwf as pw
    import he_2p_ver_pe as vpe
    import he_2p_ver_pe_tail as vpt
    import he_2p_ver_pe_v as vpv
    import he_2p_verd as vd
    vpe.install()
    vd.dp.hb.install()
    vd.all_terms((1, 2, 3))
    basis = vpt.de_basis(omega, _sets(), 0, pw.LADDERS["r2xa"], vpv.parse(set_variants(omega)[1])[1])
    random.seed(seed)
    sample = random.sample(basis, m)
    t = time.time()
    vd.ver.build(sample, 1, L="De")
    return len(basis), elements(m), time.time() - t


def fit_cost(m1, t1, m2, t2):
    """(seconds per function, seconds per element) from t = a m + b m(m + 1)/2 at two sample sizes."""
    e1, e2 = elements(m1), elements(m2)
    b = (t2 - t1 * m2 / m1) / (e2 - e1 * m2 / m1)
    return (t1 - b * e1) / m1, b


GAP_FILES = {"w5": "he_el1p_design_gaps_output.txt", "pe4": "he_2p_ver_pe_v_output.txt",
             "tail4": "he_2p_ver_pe_tail_output.txt"}


def _read(name):
    with open(os.path.join(HERE, GAP_FILES[name]), encoding="utf-8") as f:
        return f.read()


def gap_values():
    """{(omega, channel, basis): (functions, gap)} from the stored outputs (mpmath numbers at 30 digits)."""
    import re
    import mpmath as mp
    mp.mp.dps = 30
    w5 = _read("w5")
    exact = {}
    for om, cpe, cde in re.findall(r"on Phi directly at omega (\d) [^\n]*\n(?:.*\n)*?\s+c_S \S+, c_Pe (\S+), c_De (\S+);",
                                   w5):
        exact[int(om)] = {"Pe": mp.mpf(cpe), "De": mp.mpf(cde)}
    c = {}
    pe4 = _read("pe4")
    c[(4, "Pe", "plain")] = (441, re.search(r"\n  base: 441 functions, c_Pe (\S+)\n", pe4).group(1))
    tail4 = _read("tail4")
    c[(4, "Pe", "sets")] = (546, re.search(r"set:5,3/5@4\+set:5,2@4\+set:5/4,2@4: 546 functions, c_Pe (\S+),", tail4).group(1))
    c[(4, "De", "plain")] = (1270, re.search(r"³Dᵉ 4 r2xa base: 1270 functions, c_De (\S+) ", tail4).group(1))
    c[(4, "De", "sets")] = (1550, re.search(r"³Dᵉ 4 r2xa set:5,3/5@4\+set:5,2@4\+set:5/4,2@4\+set:5/2,2@4: 1550 functions, "
                                            r"c_De (\S+) ", tail4).group(1))
    m = re.search(r"\n  base: (\d+) functions, c_Pe (\S+), gap", w5)
    c[(5, "Pe", "plain")] = (int(m.group(1)), m.group(2))
    m = re.search(r"\n  set:5,3/5@5\+set:5,2@5\+set:5/4,2@5: (\d+) functions, c_Pe (\S+), gap", w5)
    c[(5, "Pe", "sets")] = (int(m.group(1)), m.group(2))
    m = re.search(r"³Dᵉ 5 r2xa base: (\d+) functions, c_De (\S+) ", w5)
    c[(5, "De", "plain")] = (int(m.group(1)), m.group(2))
    m = re.search(r"³Dᵉ 5 r2xa set:5,3/5@5\+set:5,2@5\+set:5/4,2@5\+set:5/2,2@5: (\d+) functions, c_De (\S+) ", w5)
    c[(5, "De", "sets")] = (int(m.group(1)), m.group(2))
    return {key: (n, exact[key[0]][key[1]] - mp.mpf(v)) for key, (n, v) in c.items()}


def print_gaps():
    import mpmath as mp
    g = gap_values()
    print("W3c run 112: the source gaps c_L(Phi) - c_L(basis) of P_ver's ³Pᵉ and ³Dᵉ channels on r2xa, plain (chan_for's) "
          "and with the draft's sets, at omega 4 (stored outputs of runs 97 and 99) and omega 5 (this run); section 115's "
          f"bound gap x K_below x A with K_below {K_BELOW:.1e} (NOTES.md section 128). Estimates on finite bases.", flush=True)
    for om in (4, 5):
        for L in ("Pe", "De"):
            (n0, g0), (n1, g1) = g[(om, L, "plain")], g[(om, L, "sets")]
            bnd = ", ".join(f"A {a} ({f}) {float(g1) * K_BELOW * a:.2e}" for f, a in A_BY_FORM.items())
            print(f"  omega {om} {L}: plain {n0} functions, gap {mp.nstr(g0, 5)}; sets {n1}, gap {mp.nstr(g1, 5)}; "
                  f"plain/sets {mp.nstr(g0 / g1, 4)}; bound {bnd}", flush=True)
    for L in ("Pe", "De"):
        for b in ("plain", "sets"):
            print(f"  {L} {b}: gap at omega 5 / gap at omega 4 = {mp.nstr(g[(5, L, b)][1] / g[(4, L, b)][1], 4)}",
                  flush=True)
    return g


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "gaps":
        print_gaps()
    elif len(sys.argv) > 1 and sys.argv[1] == "hbcost":
        om, m, seed = (int(x) for x in sys.argv[2:5])
        n, el, dt = hbcost(om, m, seed)
        print(f"hbcost omega {om}: four-set ³Dᵉ basis on r2xa {n} functions, sample {m} (seed {seed}), {el} elements, "
              f"{dt:.2f} s, {1000 * dt / el:.2f} ms per element (one worker)", flush=True)
    else:
        main()
