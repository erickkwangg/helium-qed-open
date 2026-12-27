"""W3c run 119: P_pwf's 3Pe and 3De channel kinds for rule HE2P-E1's draft (NOTES.md section 128's open item 2;
section 135), A DRAFT. Blind to the lead (section 0). Estimates on finite bases; nothing is compared with the lead's or a
published value. No value of E_L1, no QED number.

NOT THE RULE, AND NO ROW OF THE RULE. The draft (section 128) gives P_pwf's 3Pe and 3De channels as chan_for's with
extra powers (at least extra3) and leaves open whether they should also take P_ver's sets ((5, 3/5), (5, 2), (5/4, 2)
to degree omega in 3Pe; those and (5/2, 2) in 3De; he_el1p_design.set_variants). This file measures, on small channel
bases that are never the rule's, what each kind does to P_pwf's rows at fixed Phi.

Kinds (3S is chan_for's at extra 0 in every kind, so a step between kinds is 3Pe's and 3De's alone; P_pwf's rows are a
sum over channels):
    plain     chan_for's 3Pe and 3De at extra 0 (the stored records of section 134, he_el1p_pwf_sep/)
    x1, x2    chan_for's 3Pe and 3De at extra 1 and 2 (P_pwf's own kind, sections 105 and 106)
    sets      P_ver's set bases (he_2p_ver_pe_v.pe_basis and he_2p_ver_pe_tail.de_basis with
              he_el1p_design.set_variants(omega_ch)), extra 0
    sets_x1   the same at extra 1

Each kind is one channel build (he_el1p_pwf.channel with bases=), one Phi (he_el1p_pwf.phi, shared by the kinds of a
job), and the rows at G(12)'s 36 nodes by he_el1p_pwf_rows.build, unchanged, with its guards (a) and (e). The measure is
he_el1p_pwf_rows.lin, the draft estimator with every constant 0 and each part's 2³S pole in closed form: linear in the
rows, so a step between kinds at fixed Phi is an I1 value (section 134). The gap of a kind is limit - A1 direct per part
(section 133's last bullet; A1 is Phi's, the same for every kind).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_pwf_kinds.py build OMEGA_CH KINDS [WORKERS [OMEGA_PHI]]
          (KINDS comma-separated; records he_el1p_pwf_kinds/kind_ch<OMEGA_CH>_<KIND>_phi<OMEGA_PHI>.json)
      python helium/checks/w3c/he_el1p_pwf_kinds.py read   (the table; output he_el1p_pwf_kinds_output.txt)
      python helium/checks/w3c/he_el1p_pwf_kinds.py sizes  (the kinds' sizes at omega_ch 2 to 4, no matrix)
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

import he_el1p_pwf as F  # noqa: E402
import he_el1p_pwf_rows as PR  # noqa: E402
import he_el1p_rows as R  # noqa: E402

LADDER = "r2xa"
KIND_DIR = os.path.join(HERE, "he_el1p_pwf_kinds")
KINDS = ("plain", "x1", "x2", "sets", "sets_x1")
TEXT = {"plain": "chan_for's 3Pe and 3De at extra 0",
        "x1": "chan_for's 3Pe and 3De at extra 1",
        "x2": "chan_for's 3Pe and 3De at extra 2",
        "sets": "P_ver's set bases in 3Pe (three sets) and 3De (four sets), extra 0",
        "sets_x1": "P_ver's set bases in 3Pe and 3De at extra 1"}
PARTS = PR.PARTS


def _install():
    import he_2p_pwf_gap as gap_mod
    import he_2p_ver_pe as vpe
    gap_mod.install()       # he_el1p_pwf_rows.build's dense ladders first, as there
    vpe.install()


def bases_for(omega_ch, kind, ladder=LADDER):
    """{L: basis} of the kind: 3S chan_for's at extra 0, 3Pe and 3De by the kind."""
    import he_2p_channels as C
    import he_2p_pwf as pw
    import he_2p_ver_pe_tail as vpt
    import he_2p_ver_pe_v as vpv
    import he_el1p_design as des
    _install()
    steep = pw.LADDERS[ladder]
    out = {"S": list(C.chan_for(omega_ch, pw.SETS, 0, steep=steep)["S"])}
    if kind in ("plain", "x1", "x2"):
        extra = {"plain": 0, "x1": 1, "x2": 2}[kind]
        ch = C.chan_for(omega_ch, pw.SETS, extra, steep=steep)
        out["Pe"], out["De"] = list(ch["Pe"]), list(ch["De"])
    elif kind in ("sets", "sets_x1"):
        extra = 0 if kind == "sets" else 1
        pe, de = des.set_variants(omega_ch)
        out["Pe"] = list(vpv.pe_basis(omega_ch, pw.SETS, extra, steep, vpv.parse(pe)[1]))
        out["De"] = list(vpt.de_basis(omega_ch, pw.SETS, extra, steep, vpv.parse(de)[1]))
    else:
        raise ValueError(f"kind {kind!r}: one of {KINDS}")
    assert C.chan_for is vpv.ORIGINAL
    return out


def name_of(omega_ch, kind):
    return f"kind_ch{omega_ch}_{kind}"


def build(omega_ch, kinds, workers=2, omega_phi=7, out_dir=KIND_DIR):
    """One Phi, then per kind one channel build and its record (he_el1p_pwf_rows.build, unchanged), with the kind's
    text added to the record."""
    _install()
    ph = F.phi(omega_phi, workers=workers)
    print(f"  Phi({omega_phi}) and delta psi in {ph['seconds']} s", flush=True)
    made = {}
    for kind in kinds:
        nm = name_of(omega_ch, kind)
        rec = PR.build(nm, omega_ch, LADDER, 0, workers, (omega_phi,), R.DEFAULT_PANELS, out_dir=out_dir,
                       bases=bases_for(omega_ch, kind), phis={omega_phi: ph})[omega_phi]
        rec["kind"] = f"{kind}: {TEXT[kind]}; 3S chan_for's at extra 0 (the header's extra is 3S's)"
        R.write(rec, os.path.join(out_dir, R.fname(nm, omega_phi, R.DEFAULT_PANELS)))
        made[kind] = rec
    return made


def records(omega_phi=7, kind_dir=KIND_DIR, sep_dir=PR.SEP, sepx_dir=PR.SEP_EXTRA):
    """{(omega_ch, kind): record}: the kinds' records, the stored plain records of section 134 (he_el1p_pwf_sep/) and
    the stored all-channel extra 1 record (he_el1p_pwf_sep_extra/, kind 'all_x1')."""
    out = {}
    for (om, c), r in PR.sep_records(sep_dir).items():
        if om == omega_phi:
            out[(c, "plain")] = r
    if os.path.isdir(sepx_dir):
        for f in sorted(os.listdir(sepx_dir)):
            if f.endswith(f"_phi{omega_phi}.json"):
                r = json.load(open(os.path.join(sepx_dir, f), encoding="utf-8"))
                out[(r["omega_ch"], "all_x1")] = r
    if os.path.isdir(kind_dir):
        for f in sorted(os.listdir(kind_dir)):
            if f.startswith("kind_ch") and f.endswith(f"_phi{omega_phi}.json"):
                r = json.load(open(os.path.join(kind_dir, f), encoding="utf-8"))
                kind = r["name"].split("_", 2)[2]
                if (r["omega_ch"], kind) in out:
                    raise SystemExit(f"two records of ({r['omega_ch']}, {kind})")
                out[(r["omega_ch"], kind)] = r
    return out


def lins(r):
    """lin's I1 per part, and B + Q."""
    out = {u: PR.lin(r, u)[0] for u in PARTS}
    out["B+Q"] = out["B"] + out["Q"]
    return out


def gap(r, u):
    return mp.mpf(r["limit"][u]) - mp.mpf(r["A1 direct"][u])


def at_top(ra, rb, u):
    """k (smooth_u(b) - smooth_u(a)) at P2's last node (k about 9 584), and the limits' step limit_u(b) - limit_u(a):
    how much of the basis step's large-k limit the rows reach inside K."""
    top = lambda r: max((x for x in r["rows"] if x["panel"] == "P2"), key=lambda x: mp.mpf(x["k"]))   # noqa: E731
    xa, xb = top(ra), top(rb)
    assert xa["k"] == xb["k"]
    k = mp.mpf(xa["k"])
    return k * (mp.mpf(xb[f"{u} smooth"]) - mp.mpf(xa[f"{u} smooth"])), mp.mpf(rb["limit"][u]) - mp.mpf(ra["limit"][u])


def added(ra, rb):
    """Functions added in 3Pe and 3De from a to b (3S must be equal)."""
    ca, cb = ra["channels"], rb["channels"]
    return cb["Pe"] - ca["Pe"] + cb["De"] - ca["De"], cb["S"] - ca["S"]


PAIRS = (("plain", "x1", "the extra step 0 -> 1 in 3Pe and 3De"),
         ("x1", "x2", "the extra step 1 -> 2 in 3Pe and 3De"),
         ("plain", "sets", "P_ver's sets added to 3Pe and 3De"),
         ("sets", "sets_x1", "the extra step 0 -> 1 on the set bases"),
         ("plain", "sets_x1", "sets and one extra power together"),
         ("x1", "all_x1", "the extra step 0 -> 1 in 3S alone (the stored all-channel extra 1 record minus x1)"))


def read(omega_phi=7, kind_dir=KIND_DIR, sep_dir=PR.SEP, sepx_dir=PR.SEP_EXTRA):
    """The kinds' table at Phi(omega_phi): per omega_ch each kind's gaps and lin, the steps of PAIRS, the extra steps'
    ratio, the overlap of the sets with one extra power, and the steps' change with omega_ch."""
    recs = records(omega_phi, kind_dir, sep_dir, sepx_dir)
    chs = sorted({c for c, _ in recs})
    lines = [f"he_el1p_pwf_kinds.py read (W3c run 119): P_pwf's 3Pe and 3De channel kinds at fixed Phi({omega_phi}) on "
             f"chan_for's {LADDER} channels (3S at extra 0 in every kind but all_x1), through the draft estimator "
             "(he_el1p_pwf_rows.lin: every constant 0, each part's 2³S pole in closed form at its record's k0). A step "
             "between kinds at fixed Phi is an I1 value. Exploratory; never a basis of the rule. Estimates; no value "
             "of E_L1."]
    with mp.workdps(40):
        L = {key: lins(r) for key, r in recs.items()}
        for c in chs:
            kinds = [k for k in KINDS + ("all_x1",) if (c, k) in recs]
            lines.append(f"omega_ch {c}:")
            for k in kinds:
                r = recs[(c, k)]
                lines.append(f"  {k}: channels {r['channels']}; k0 {r['k0'][:14]}; gap limit - A1 direct: " + ", ".join(
                    f"{u} {mp.nstr(gap(r, u), 5)}" for u in PARTS) + "; lin I1 (constants 0): " + ", ".join(
                    f"{u} {mp.nstr(L[(c, k)][u], 10)}" for u in PARTS + ("B+Q",)))
            for a, b, what in PAIRS:
                if (c, a) not in recs or (c, b) not in recs:
                    continue
                ra, rb = recs[(c, a)], recs[(c, b)]
                if ra["omega"] != rb["omega"] or ra["A1 direct"] != rb["A1 direct"] or ra["E2"] != rb["E2"] or (
                        ra["channels"]["S"] == rb["channels"]["S"] and ra["k0"] != rb["k0"]):
                    raise SystemExit(f"({c}, {a}) and ({c}, {b}) are not on the same Phi (or 3S)")
                n_pd, n_s = added(ra, rb)
                st = {u: L[(c, b)][u] - L[(c, a)][u] for u in PARTS + ("B+Q",)}
                dg = {u: gap(rb, u) - gap(ra, u) for u in PARTS}
                lines.append(f"  {a} -> {b} ({what}; +{n_pd} functions in 3Pe and 3De, +{n_s} in 3S): step in I1 " +
                             ", ".join(f"{u} {mp.nstr(st[u], 8)}" for u in PARTS + ("B+Q",)) +
                             (f"; per added function, B + Q {mp.nstr(st['B+Q'] / (n_pd + n_s), 4)}"
                              if n_pd + n_s else "") +
                             "; the gap's change " + ", ".join(f"{u} {mp.nstr(dg[u], 4)}" for u in PARTS))
                tops = {u: at_top(ra, rb, u) for u in ("B", "Q")}
                lines.append("    at k ~ 9 584, k x the smooth rows' step against the limits' step: " + "; ".join(
                    f"{u} {mp.nstr(t, 4)} of {mp.nstr(lim, 4)} ({mp.nstr(t / lim, 3) if lim else '-'})"
                    for u, (t, lim) in tops.items()))
            if all((c, k) in recs for k in ("plain", "x1", "x2")):
                s1 = {u: L[(c, "x1")][u] - L[(c, "plain")][u] for u in PARTS + ("B+Q",)}
                s2 = {u: L[(c, "x2")][u] - L[(c, "x1")][u] for u in PARTS + ("B+Q",)}
                lines.append("  extra steps' ratio (x1 -> x2)/(plain -> x1): " + ", ".join(
                    f"{u} {mp.nstr(s2[u] / s1[u], 4)}" for u in PARTS + ("B+Q",)))
            if all((c, k) in recs for k in ("plain", "x1", "sets", "sets_x1")):
                e0 = {u: L[(c, "x1")][u] - L[(c, "plain")][u] for u in PARTS + ("B+Q",)}
                es = {u: L[(c, "sets_x1")][u] - L[(c, "sets")][u] for u in PARTS + ("B+Q",)}
                lines.append("  the extra step on the sets over the extra step on plain (overlap = 1 - this): " +
                             ", ".join(f"{u} {mp.nstr(es[u] / e0[u], 4)}" for u in PARTS + ("B+Q",)))
        if len(chs) > 1:
            for a, b, what in PAIRS[:3]:
                both = [c for c in chs if (c, a) in recs and (c, b) in recs]
                if len(both) > 1:
                    st = {c: L[(c, b)]["B+Q"] - L[(c, a)]["B+Q"] for c in both}
                    lines.append(f"{a} -> {b} in B + Q by omega_ch: " + "; ".join(
                        f"{c}: {mp.nstr(v, 6)}" for c, v in st.items()) + "; ratio " + ", ".join(
                        f"{c2}/{c1} {mp.nstr(st[c2] / st[c1], 4)}" for c1, c2 in zip(both, both[1:])))
    lines.append("guards (a) and (e) per record: " + "; ".join(
        f"({c}, {k}): (a) max "
        f"{max(abs(float(v)) for x in r['rows'] if '(a)' in x for v in x['(a)'].values()):.1e}, (e) max "
        f"{max(abs(float(v)) for x in r['rows'] if '(e)' in x and isinstance(x['(e)'], dict) for v in x['(e)'].values()):.1e}"
        for (c, k), r in sorted(recs.items())))
    lines.append("seconds per record (channel build, phi, attach, rows on workers): " + "; ".join(
        f"({c}, {k}): {r['seconds channel']}, {r['seconds phi']}, {r['seconds attach']}, {r['seconds rows']} on "
        f"{r['workers']}" for (c, k), r in sorted(recs.items())))
    print("\n".join(lines))
    return lines


def sizes(omegas=(2, 3, 4)):
    lines = ["he_el1p_pwf_kinds.py sizes (W3c run 119): functions per channel of each kind (no matrix built)"]
    for om in omegas:
        lines.append(f"omega_ch {om}: " + "; ".join(
            f"{k} {dict((L, len(b)) for L, b in bases_for(om, k).items())}" for k in KINDS))
    print("\n".join(lines))
    return lines


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "build":
        build(int(a[1]), a[2].split(","), int(a[3]) if len(a) > 3 else 2, int(a[4]) if len(a) > 4 else 7)
    elif a and a[0] == "read":
        out = read()
        with open(os.path.join(HERE, "he_el1p_pwf_kinds_output.txt"), "w", encoding="utf-8") as fh:
            fh.write("\n".join(out) + "\n")
    elif a and a[0] == "sizes":
        sizes()
    else:
        raise SystemExit(__doc__)
