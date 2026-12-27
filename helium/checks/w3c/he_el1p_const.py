"""W3c run 121: Phi's large-k constants of P_L1 for 2³P in code, for rule HE2P-E1's draft (NOTES.md section 128's
constants clause; section 137), A DRAFT: it names no basis of the rule and fixes no clause. Blind to the lead (section
0). Every helium number is an exact sum on a finite trial state or an estimate on finite bases; nothing is compared with
the lead's or a published value. No row is read, no integral over k is formed, no value of E_L1, no QED number.

What the draft's constants clause asks (section 128): Phi's own constants, as rule HE-E1 took psi's for 2³S,
  A1 = A1 direct[d] + A1 direct[Q] on Phi and delta psi (section 84; he_el1p_sum.a1 reads it from the P_pwf record);
  B1(Phi), C1(Phi) by section 42's cusp forms, with the printed B1 and C1 for u_BC;
  D1 = D1,pr(Phi) + kappa rho(Phi): D1,pr appendix A's printed D1 in reading (b) (sections 91, 92) on the rule's one
  delta psi (Phi's shared basis plus run 69's steep set r4, degree 3, c <= 1, plus psteep_set(r4, 3); section 93),
  kappa section 122's, rho the s-wave cusp ratio of Phi.

Here:
  cusp(omega)    exact rationals on Phi(omega) (he_2p_b2.state, at_nucleus, m4, norm_n; section 52): d = 4 pi <delta3(r1)
        + delta3(r2)> = 32 m(g, g)/N, c = -m(g, h)/m(g, g), rho = m(h, h)/(Z^2 m(g, g)) - 1 and section 42's
        dev = <d (psi1 + Z psi)^2>/(Z^2 <d psi^2>) = [m(h, h) + 2 Z m(g, h) + Z^2 m(g, g)]/(Z^2 m(g, g)), with the
        weight r2^4 of a P state's s wave at the nucleus (Phi^j -> -r2^j [g(r2) + r1 h(r2)] as r1 -> 0, he_2p_b2);
  bc(cu)    printed B1 = sqrt2 Z^2 pi <d1 + d2> = sqrt2 Z^2 d/4, C1 = Z^3 pi <d1 + d2> = Z^3 d/4 (he_2p_lnk_refit's forms,
        the same as he_el1.psi_constants' (Z^2/sqrt2) d0 and (Z^3/2) d0 with d0 = d/2), and the cusp forms
        B1(Phi) = B1 (1 - dev), C1(Phi) = C1 [1 + 3 (c/Z - 1) - 2 rho] (he_pl1_bown: per electron B/B1 = 1 - (psi1 +
        Z psi0)^2/(Z psi0)^2, second order in the cusp error; C/C1 = 3x - 2x^2, first order);
  d1pr_build(omega, workers)    D1,pr in reading (b) on Phi(omega) with the rule's delta psi, both forms, by
        he_2p_t2.one_row unchanged (extra = psteep_set("r4", 3), no rung study): run 76's doubled first-order sum
        (he_2p_d1_output.txt) + E4 (2<1/r> - 4E) with E4 = <H_X> of the same solve + the p delta p term (b) + T2_X;
        records in he_el1p_const_rows.json (he_2p_t2_ladder_rows.json, which holds omega 4 to 6 with psteep, is not
        written);
  d1pr(omega)    the stored record (this file's, else he_2p_t2_ladder_rows.json's "omega r4 deg 3 c 1 + psteep r4 deg 3");
  KAPPA    section 122's kappa ranges (he_2p_d1_gap_output.txt and its build5 reading), by form, C1 model and the
        response basis's omega (4 or 5), and g = kappa rho(Phi) with its range;
  constants(omega, form, model, pwf=None)    A1 (from a P_pwf record, if given), B1, C1, D1 for the estimator
        (he_el1p.estimate's dict), model "cusp" (section 42's B1(Phi), C1(Phi), and kappa from the fits with the cusp
        model's C1) or "printed" (the printed B1 and C1, and kappa from the fits with the printed C1): the pair u_BC
        compares; with D1's parts and the half range of kappa rho;
  check    every exact sum against the stored tables (section 52's d, c, rho at every printed digit; section 122's
        printed B1 and C1 on Phi(2) to Phi(4) from he_2p_d1_gap_rows.json's dsum, and its D1,pr on the omega 4 and 5
        records' delta psi bases), the stored psteep records' D1,pr against their parts, and the estimator's answer to
        the constants (he_el1p.slopes; section 129: -1, -607.41, -85.084, -13.470).

Open for the rule (section 137): which model (cusp or printed) is the value and which is u_BC; kappa on the rule's
delta psi (section 122 measured it without psteep_set, and section 93 found psteep moves the rows' D about twice as much
as T2, so g has a delta psi part kappa rho does not hold); the formula's own error for 2³P (section 128's open item 4);
the T2 ladder's tail beyond r4's rung 7 (+0.0025 at omega 5, section 92) and the c <= 2 step (+0.0002).

Run:  python helium/checks/w3c/he_el1p_const.py check            (the checks and the constants table; a minute or two;
                                                                output he_el1p_const_output.txt)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_const.py d1pr WORKERS OMEGA ...   (D1,pr on Phi(OMEGA) with the
          rule's delta psi; run 121: 2 7, about 10 minutes; records he_el1p_const_rows.json; printout
          he_el1p_const_d1pr_output.txt)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_const.py gap [WORKERS]   (section 122's build at omega_c 4 on r4
          with Phi(2), Phi(3), Phi(4) and psteep_set(r4, 3) in delta psi's basis; run 121: 4 workers, 1 003 s; record
          he_el1p_const_gap_rows.json; printout he_el1p_const_gap_build_output.txt)
      python helium/checks/w3c/he_el1p_const.py gap_read   (kappa with and without psteep; output
          he_el1p_const_gap_output.txt)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_const.py steps [WORKERS [OMEGA]]   (after run 121's push:
          section 92's two T2 steps on the rule's delta psi at Phi(OMEGA), r4x and c <= 2 with psteep; run 121: 4 7,
          429 s; records in he_el1p_const_rows.json; printout he_el1p_const_steps_output.txt)
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

Z = 2
DPS = 40
ROWS = os.path.join(HERE, "he_el1p_const_rows.json")
T2_LADDER_ROWS = os.path.join(HERE, "he_2p_t2_ladder_rows.json")
OUTPUT = os.path.join(HERE, "he_el1p_const_output.txt")
PSTEEP = ("r4", 3)                     # section 93: psteep_set(r4, 3) in the rule's one delta psi
DPSI = ("r4", 3, 1)                    # run 69's steep set: ladder r4, degree 3, c <= 1 (he_2p_t2.LADDER, DEG, MAX_C)

# Section 122's kappa = dg/(rho_a - rho_ref) ranges (he_2p_d1_gap_output.txt: the omega 4 response basis "4 r4" with
# Phi(2), Phi(3) against Phi(4); after its first push the omega 5 basis "5 r4" with Phi(3), Phi(4) against Phi(5)), over
# the two stable fit forms and the four short windows, by delta psi form and C1 model. Both differences of a basis
# together (the table's two kappa columns), as section 122 read g = kappa rho from them.
KAPPA = {("B", "cusp", 4): ("1083", "1865"), ("B", "printed", 4): ("763", "1477"),
         ("A", "cusp", 4): ("146", "645"), ("A", "printed", 4): ("-193", "257"),
         ("B", "cusp", 5): ("1060", "1363"), ("B", "printed", 5): ("749", "984"),
         ("A", "cusp", 5): ("331", "636"), ("A", "printed", 5): ("-46", "301")}
KAPPA_BASIS = 5                        # the draft's choice to propose: the omega 5 basis, whose fits hold better


def _mpf(q):
    """mpf of an fmpq (exact rational) at the current precision."""
    return mp.mpf(int(q.p)) / mp.mpf(int(q.q))


def cusp(omega):
    """Exact sums on Phi(omega): d, c, rho and dev (fmpq), with the state's size and energy."""
    import he_2p_b2 as b2
    st, x = b2.state(omega)
    g, h = b2.at_nucleus(st.basis, x)
    N = b2.norm_n(st.basis, x)
    mgg, mgh, mhh = b2.m4(g, g), b2.m4(g, h), b2.m4(h, h)
    return {"omega": omega, "N_phi": len(st.basis), "E": st.energy.mid().str(25, radius=False),
            "d": 32 * mgg / N, "c": -mgh / mgg, "rho": mhh / (Z ** 2 * mgg) - 1,
            "dev": (mhh + 2 * Z * mgh + Z ** 2 * mgg) / (Z ** 2 * mgg)}


def bc(cu):
    """Printed B1 and C1 on Phi's own d, and section 42's cusp forms B1(Phi), C1(Phi) (mpf)."""
    mp.mp.dps = DPS
    d, c, rho, dev = (_mpf(cu[k]) for k in ("d", "c", "rho", "dev"))
    b1 = mp.sqrt(2) * Z ** 2 * d / 4
    c1 = mp.mpf(Z) ** 3 * d / 4
    return {"B1pr": b1, "C1pr": c1, "B1": b1 * (1 - dev), "C1": c1 * (1 + 3 * (c / Z - 1) - 2 * rho),
            "cz": c / Z - 1, "rho": rho, "dev": dev, "d": d}


def _key(omega):
    return f"{omega} r4 deg 3 c 1 + psteep r4 deg 3"


def d1pr_build(omega, workers=2, path=ROWS):
    """D1,pr in reading (b) on Phi(omega) with the rule's delta psi, by he_2p_t2.one_row unchanged (no rung study)."""
    import he_2p_t2 as t2
    t0 = time.time()
    extra = t2.psteep_set(*PSTEEP)
    rec = t2.one_row(omega, workers, t2.run76_first_order(), False, extra=extra, extra_rungs=0)
    rec["seconds"] = round(time.time() - t0)
    stored = json.load(open(path)) if os.path.exists(path) else {}
    stored[_key(omega)] = rec
    with open(path, "w") as fh:
        json.dump(stored, fh, indent=1)
    return rec


STEP_VARIANTS = {"r4x": ("r4x", 3, 1), "c2": ("r4", 3, 2)}     # the T2 steps on the rule's delta psi (after the push)


def _step_key(omega, variant):
    lad, deg, mc = STEP_VARIANTS[variant]
    return f"{omega} {lad} deg {deg} c {mc} + psteep r4 deg 3"


def t2_steps_build(omega=7, workers=4, path=ROWS, variants=("r4x", "c2")):
    """Section 92's two T2 steps on the rule's delta psi at Phi(omega): run 69's set on r4x (two more rungs) or with
    c <= 2, each with psteep_set(r4, 3), by he_2p_t2.one_row unchanged; one record each, beside d1pr_build's."""
    import he_2p_t2 as t2
    extra = t2.psteep_set(*PSTEEP)
    out = {}
    for v in variants:
        lad, deg, mc = STEP_VARIANTS[v]
        t0 = time.time()
        rec = t2.one_row(omega, workers, t2.run76_first_order(), False, ladder=lad, deg=deg, max_c=mc, extra=extra,
                         extra_rungs=0)
        rec["seconds"] = round(time.time() - t0)
        stored = json.load(open(path)) if os.path.exists(path) else {}
        stored[_step_key(omega, v)] = rec
        with open(path, "w") as fh:
            json.dump(stored, fh, indent=1)
        out[v] = rec
    return out


def t2_steps_rule(omega=7, path=ROWS):
    """The two T2 steps at Phi(omega) on the rule's delta psi (records of t2_steps_build), per form: r4x minus r4 (the
    s ladder's rungs 8 and 9; their geometric rest at section 92's ratio is added in `tail`) and c <= 2 minus c <= 1."""
    mp.mp.dps = DPS
    st = json.load(open(path))
    base = st[_key(omega)]
    x, c2 = st[_step_key(omega, "r4x")], st[_step_key(omega, "c2")]
    ratio = t2_steps()["ratio 9/8"]
    out = {}
    for f in ("B", "A"):
        t = mp.mpf(base[f"T2_{f}"])
        r89 = mp.mpf(x[f"T2_{f}"]) - t
        out[f] = {"rungs 8, 9": r89, "tail": r89 * (1 + ratio ** 2 / (1 - ratio) / (1 + ratio)),
                  "c2": mp.mpf(c2[f"T2_{f}"]) - t, "N": (x["N"], c2["N"])}
    return out


def d1pr(omega):
    """The stored D1,pr record on the rule's delta psi: this file's records, else he_2p_t2_ladder_rows.json's."""
    for path in (ROWS, T2_LADDER_ROWS):
        if os.path.exists(path):
            st = json.load(open(path))
            if _key(omega) in st:
                return st[_key(omega)], os.path.basename(path)
    raise KeyError(f"no D1,pr record for omega {omega} with psteep_set{PSTEEP}")


def d1pr_parts(omega):
    """D1,pr's parts from run 76's stored terms and a record: (sum, E4 term, p delta p (b), T2) per form."""
    import he_2p_t2 as t2
    mp.mp.dps = DPS
    rec, src = d1pr(omega)
    fo = t2.run76_first_order()[omega]
    out = {}
    for f in ("B", "A"):
        e4 = mp.mpf(rec[f"E1_{f}"]) * fo["e4fac"]
        t2v = mp.mpf(rec[f"T2_{f}"])
        out[f] = {"first-order sum": fo["sum"], "E4 term": e4, "p delta p (b)": fo["pdp_b"], "T2": t2v,
                  "D1pr": fo["sum"] + e4 + fo["pdp_b"] + t2v, "stored": mp.mpf(rec[f"D1_b_{f}"]), "N": rec["N"]}
    return out, src


T2_ROWS = os.path.join(HERE, "he_2p_t2_rows.json")


def t2_steps():
    """Section 92's delta psi basis steps of T2 (so of D1,pr) at omega 5, from the stored records (run 69's set, no
    psteep): the s ladder's tail beyond r4's rung 7 (r4x's rungs 8 and 9, plus their geometric rest after rung 9 at
    form (A)'s last ratio; the rungs are stored for form (A) only, so form (B) takes (A)'s rest), the c <= 2 step and
    the degree 5 step, per form. Section 92: the p-steep ladder has converged at its rung 7, so it has no tail here."""
    mp.mp.dps = DPS
    base = json.load(open(T2_ROWS))["5"]
    lad = json.load(open(T2_LADDER_ROWS))
    x = lad["5 r4x deg 3 c 1"]
    rungs = {r[0]: mp.mpf(r[2]) for r in x["rungs_A"]}
    s8 = rungs[8] - rungs[7]
    s9 = mp.mpf(x["T2_A"]) - rungs[8]
    ratio = s9 / s8
    rest = s9 * ratio / (1 - ratio)
    out = {"ratio 9/8": ratio, "rest": rest}
    for f in ("B", "A"):
        t = mp.mpf(base[f"T2_{f}"])
        out[f] = {"tail": mp.mpf(x[f"T2_{f}"]) - t + rest,
                  "c2": mp.mpf(lad["5 r4 deg 3 c 2"][f"T2_{f}"]) - t,
                  "deg5": mp.mpf(lad["5 r4 deg 5 c 1"][f"T2_{f}"]) - t}
    out["check rung 7 = r4"] = rungs[7] - mp.mpf(base["T2_A"])
    return out


def u_bc(omega, form="B", cu=None, basis=KAPPA_BASIS):
    """I1 with the printed pair (B1, C1 and the printed C1's kappa) minus I1 with the cusp pair, by the estimator's
    slopes (it is linear in the constants, and the slopes are the same for any rows on G(12)): rule HE-E1's u_BC with
    D1's kappa taken with each C1 model."""
    import he_el1p as e1
    mp.mp.dps = DPS
    cu = cusp(omega) if cu is None else cu
    a = constants(omega, form, "cusp", cu=cu, basis=basis)
    b = constants(omega, form, "printed", cu=cu, basis=basis)
    rows = {k: (mp.mpf(0), mp.mpf(0)) for k in e1.grid()}
    sl = e1.slopes(rows, {n: mp.mpf(0) for n in ("A1", "B1", "C1", "D1")})
    parts = {n: sl[n] * (b[n] - a[n]) for n in ("B1", "C1", "D1")}
    return mp.fsum(parts.values()), parts


def kappa_g(rho, form="B", model="cusp", basis=KAPPA_BASIS):
    """g = kappa rho over section 122's kappa range: (low, high, middle, half range)."""
    lo, hi = (mp.mpf(v) * rho for v in KAPPA[(form, model, basis)])
    lo, hi = min(lo, hi), max(lo, hi)
    return lo, hi, (lo + hi) / 2, (hi - lo) / 2


def constants(omega, form="B", model="cusp", pwf=None, cu=None, basis=KAPPA_BASIS, t2_tail=False):
    """The estimator's constants on Phi(omega) (he_el1p.estimate's dict), with D1's parts. A1 from a P_pwf record
    (he_el1p_sum.a1) if one is given, else absent. model "cusp": B1(Phi), C1(Phi) and kappa with the cusp model's C1;
    "printed": the printed B1, C1 and kappa with the printed C1. With t2_tail, D1,pr also takes section 92's T2 steps
    (the s ladder's tail and the c <= 2 step): t2_tail True takes them as measured at omega 5 without psteep
    (`t2_steps`), as section 92's 'about -127.50' did; t2_tail "rule" takes them on the rule's delta psi at this omega
    (`t2_steps_rule`, records of `t2_steps_build`; run 121 made them at omega 7)."""
    mp.mp.dps = DPS
    cu = cusp(omega) if cu is None else cu
    b = bc(cu)
    parts, src = d1pr_parts(omega)
    lo, hi, g, half = kappa_g(b["rho"], form, model, basis)
    add = mp.mpf(0)
    if t2_tail == "rule":
        st = t2_steps_rule(omega)[form]
        add = st["tail"] + st["c2"]
    elif t2_tail:
        st = t2_steps()[form]
        add = st["tail"] + st["c2"]
    out = {"B1": b["B1"] if model == "cusp" else b["B1pr"], "C1": b["C1"] if model == "cusp" else b["C1pr"],
           "D1": parts[form]["D1pr"] + add + g, "D1pr": parts[form]["D1pr"] + add, "T2 steps added": add, "g": g,
           "g range": (lo, hi), "u_g": half, "source": src}
    if pwf is not None:
        import he_el1p_sum as su
        out["A1"] = su.a1(pwf, form)
    return out


# ------------------------------------------------------------ section 122's kappa with psteep in delta psi (run 121)

GAP_PSTEEP_ROWS = os.path.join(HERE, "he_el1p_const_gap_rows.json")


def gap_build(omega_c=4, workers=4, phis=(2, 3, 4), path=GAP_PSTEEP_ROWS):
    """Section 122's build (he_2p_d1_gap.build, unchanged) with psteep_set(r4, 3) appended to delta psi's basis, so
    that kappa is measured on the rule's delta psi: he_2p_dpsi.steep_set is wrapped for the call (build's only call of
    it makes delta psi's basis fb; the functions build calls take fb as an argument), and the record goes to this run's
    file, not to he_2p_d1_gap_rows.json."""
    import he_2p_d1_gap as gap
    import he_2p_dpsi as dp
    import he_2p_t2 as t2
    extra = t2.psteep_set(*PSTEEP)
    orig, orig_rows = dp.steep_set, gap.ROWS

    def with_psteep(*a, **kw):
        return orig(*a, **kw) + extra
    dp.steep_set, gap.ROWS = with_psteep, path
    try:
        return gap.build(omega_c, "r4", workers, phis)
    finally:
        dp.steep_set, gap.ROWS = orig, orig_rows


def gap_read(path=GAP_PSTEEP_ROWS, name="4 r4", show=True):
    """kappa's ranges (he_2p_d1_gap.summary: the stable fit forms on the short windows) on this run's record with
    psteep against section 122's record on the same channel basis without it."""
    import he_2p_d1_gap as gap
    mp.mp.dps = DPS
    new = json.load(open(path))[name]
    old = gap.load(name)
    sn, so = gap.summary(new), gap.summary(old)
    lines = [f"# python helium/checks/w3c/he_el1p_const.py gap_read   (W3c run 121; NOTES.md section 137): section 122's "
             f"kappa on basis {name} with psteep_set{PSTEEP} in delta psi (N {new['N_dpsi']}) against its record "
             f"without (N {old['N_dpsi']}); ranges over the forms {gap.STABLE} and windows {gap.SHORT}"]
    for key in sn:
        for a in sn[key]:
            n, o = sn[key][a], so[key][a]
            lines.append(f"  form ({key[0]}), C1 {key[1]:7s}, Phi({a}) - Phi(4): dg {mp.nstr(n['dg'][0], 4)} to "
                         f"{mp.nstr(n['dg'][1], 4)} (without {mp.nstr(o['dg'][0], 4)} to {mp.nstr(o['dg'][1], 4)}); kappa "
                         f"{mp.nstr(n['kappa'][0], 4)} to {mp.nstr(n['kappa'][1], 4)} (without {mp.nstr(o['kappa'][0], 4)} "
                         f"to {mp.nstr(o['kappa'][1], 4)}); g(Phi(7)) {mp.nstr(n['g7'][0], 3)} to {mp.nstr(n['g7'][1], 3)}")
    for a in sorted(new["phis"]):
        pn, po_ = new["phis"][a], old["phis"][a]
        dd = {f: mp.mpf(pn["D1pr"][f]) - mp.mpf(po_["D1pr"][f]) for f in ("B", "A")}
        da = {f: mp.mpf(pn["A1 direct"][f]) - mp.mpf(po_["A1 direct"][f]) for f in ("B", "A")}
        lines.append(f"  Phi({a}): psteep's change of D1,pr (B) {mp.nstr(dd['B'], 5)}, (A) {mp.nstr(dd['A'], 5)}; of A1's "
                     f"delta psi part (B) {mp.nstr(da['B'], 4)}, (A) {mp.nstr(da['A'], 4)}")
    if show:
        print("\n".join(lines))
    return lines, sn, so


# ------------------------------------------------------------------------------------------------------------- check

B2_TABLE = os.path.join(HERE, "he_2p_b2_output.txt")
GAP_ROWS = os.path.join(HERE, "he_2p_d1_gap_rows.json")
# Section 122's table (NOTES.md): printed B1 and C1 on Phi(2), Phi(3), Phi(4), 9 significant digits there.
S122 = {2: ("44.784842", "63.335331"), 3: ("44.726943", "63.253449"), 4: ("44.748086", "63.283350")}


def b2_table(path=B2_TABLE):
    """Section 52's table (he_2p_b2_output.txt): {omega: (d, c, c/Z - 1, rho)} as printed."""
    import re
    out, om = {}, None
    for line in open(path, encoding="utf-8"):
        m = re.match(r"omega (\d+): N_P \d+, E \S+; d = (\S+);", line)
        if m:
            om = int(m.group(1))
            out[om] = {"d": m.group(2)}
            continue
        m = re.match(r"\s+cusp c = (\S+) \(c/Z - 1 = (\S+)\); rho = (\S+);", line)
        if m and om is not None:
            out[om].update(c=m.group(1), cz=m.group(2), rho=m.group(3))
    return out


def _agree(value, printed):
    """True if value rounds to the printed string's digits (mpmath's nstr at as many significant digits)."""
    s = printed.lstrip("-").replace(".", "").split("e")[0].lstrip("0")
    return mp.nstr(value, len(s)) == mp.nstr(mp.mpf(printed), len(s))


def check(omegas=(2, 3, 4, 5, 6, 7), show=True):
    import he_el1p as e1
    mp.mp.dps = DPS
    lines = []

    def say(s=""):
        lines.append(s)
        if show:
            print(s, flush=True)
    say("# python helium/checks/w3c/he_el1p_const.py check   (W3c run 121; NOTES.md section 137; a draft for rule "
        "HE2P-E1's constants; estimates on finite bases, exact sums on each Phi)")
    tab = b2_table()
    gap = json.load(open(GAP_ROWS))
    cus = {}
    say("1. exact sums on Phi(omega) against section 52's table (he_2p_b2_output.txt, every printed digit):")
    for om in omegas:
        t0 = time.time()
        cu = cusp(om)
        cus[om] = cu
        b = bc(cu)
        t = tab[om]
        ok = {"d": _agree(b["d"], t["d"]), "c": _agree(_mpf(cu["c"]), t["c"]), "c/Z - 1": _agree(b["cz"], t["cz"]),
              "rho": _agree(b["rho"], t["rho"])}
        say(f"   Phi({om}) (N_phi {cu['N_phi']}): d {mp.nstr(b['d'], 16)}, c/Z - 1 {mp.nstr(b['cz'], 6)}, rho "
            f"{mp.nstr(b['rho'], 6)}, dev {mp.nstr(b['dev'], 6)} (2 + rho - 2c/Z: "
            f"{mp.nstr(2 + b['rho'] - 2 * (b['cz'] + 1), 6)}); agree {all(ok.values())} {ok}  ({time.time() - t0:.1f} s)")
    say("2. printed B1 = sqrt2 Z^2 d/4 and C1 = Z^3 d/4 against section 122's table and its stored dsum "
        "(he_2p_d1_gap_rows.json):")
    for om, (b1s, c1s) in S122.items():
        b = bc(cus[om]) if om in cus else bc(cusp(om))
        rec = gap["4 r4"]["phis"][str(om)]
        dq = mp.mpf(rec["dsum"])
        say(f"   Phi({om}): B1 {mp.nstr(b['B1pr'], 12)} (table {b1s}: {_agree(b['B1pr'], b1s)}), C1 "
            f"{mp.nstr(b['C1pr'], 12)} (table {c1s}: {_agree(b['C1pr'], c1s)}); d - stored dsum {mp.nstr(b['d'] - dq, 3)}")
    say("3. the cusp forms on each Phi (section 42; B1(Phi)/B1 - 1 = -dev is second order, C1(Phi)/C1 - 1 = 3(c/Z - 1) "
        "- 2 rho first order):")
    for om, cu in cus.items():
        b = bc(cu)
        say(f"   Phi({om}): B1 {mp.nstr(b['B1pr'], 14)}, B1(Phi) {mp.nstr(b['B1'], 14)} (B1(Phi)/B1 - 1 = "
            f"{mp.nstr(-b['dev'], 4)}); C1 {mp.nstr(b['C1pr'], 14)}, C1(Phi) {mp.nstr(b['C1'], 14)} (C1(Phi)/C1 - 1 = "
            f"{mp.nstr(3 * b['cz'] - 2 * b['rho'], 4)})")
    say("4. D1,pr in reading (b) on the rule's delta psi (psteep_set(r4, 3) in it): parts and the stored sums")
    for om in omegas:
        try:
            parts, src = d1pr_parts(om)
        except KeyError:
            say(f"   Phi({om}): no record with psteep_set{PSTEEP}")
            continue
        for f in ("B", "A"):
            p = parts[f]
            say(f"   Phi({om}) form ({f}), delta psi N {p['N']} ({src}): first-order sum {mp.nstr(p['first-order sum'], 13)}"
                f" + E4 term {mp.nstr(p['E4 term'], 12)} + p delta p (b) {mp.nstr(p['p delta p (b)'], 12)} + T2 "
                f"{mp.nstr(p['T2'], 13)} = {mp.nstr(p['D1pr'], 13)} (stored - sum {mp.nstr(p['stored'] - p['D1pr'], 3)})")
    say("5. section 122's D1,pr on its response bases (no psteep) against run 76's terms and its stored T2 and E1:")
    import he_2p_t2 as t2
    first = t2.run76_first_order()
    for name in ("4 r4", "5 r4"):
        for a, ph in sorted(gap[name]["phis"].items()):
            if "D1pr" not in ph:
                continue
            fo = first[int(a)]
            for f in ("B", "A"):
                v = fo["sum"] + mp.mpf(ph["E1"][f]) * fo["e4fac"] + fo["pdp_b"] + mp.mpf(ph["T2"][f])
                say(f"   basis {name}, Phi({a}) form ({f}): {mp.nstr(v, 13)}, stored - this {mp.nstr(mp.mpf(ph['D1pr'][f]) - v, 3)}")
    say("6. the estimator's answer to the constants (he_el1p.slopes, any rows on G(12); section 129):")
    rows = {k: (mp.mpf(0), mp.mpf(0)) for k in e1.grid()}
    zero = {n: mp.mpf(0) for n in ("A1", "B1", "C1", "D1")}
    sl = e1.slopes(rows, zero)
    say("   " + ", ".join(f"dI1/d{n} = {mp.nstr(v, 8)}" for n, v in sl.items()))
    say("7. the constants on the Phi with a D1,pr record on the rule's delta psi (g = kappa rho over section 122's kappa "
        f"on its omega {KAPPA_BASIS} basis; A1 comes from the rule's P_pwf record, not here):")
    for om, cu in cus.items():
        try:
            d1pr(om)
        except KeyError:
            continue
        for f in ("B", "A"):
            for model in ("cusp", "printed"):
                c = constants(om, f, model, cu=cu)
                say(f"   Phi({om}) ({f}), {model:7s}: B1 {mp.nstr(c['B1'], 12)}, C1 {mp.nstr(c['C1'], 12)}, D1 "
                    f"{mp.nstr(c['D1'], 10)} = D1,pr {mp.nstr(c['D1pr'], 10)} + g {mp.nstr(c['g'], 4)} (range "
                    f"{mp.nstr(c['g range'][0], 4)} to {mp.nstr(c['g range'][1], 4)}; half range {mp.nstr(c['u_g'], 3)}, "
                    f"{mp.nstr(abs(sl['D1']) * c['u_g'], 3)} in I1)")
    say("8. D1,pr's steps with Phi on the rule's delta psi (psteep in it), and psteep's change of T2 at each omega "
        "(he_2p_t2_rows.json: run 69's set alone):")
    t2plain = json.load(open(T2_ROWS))
    prev = None
    for om in omegas:
        try:
            parts, _ = d1pr_parts(om)
        except KeyError:
            continue
        msg = []
        for f in ("B", "A"):
            dT = parts[f]["T2"] - mp.mpf(t2plain[str(om)][f"T2_{f}"])
            step = "" if prev is None else f", step from Phi({om - 1}) {mp.nstr(parts[f]['D1pr'] - prev[f]['D1pr'], 4)}"
            msg.append(f"({f}) {mp.nstr(parts[f]['D1pr'], 12)}{step}, psteep's change of T2 {mp.nstr(dT, 5)}")
        say(f"   Phi({om}): " + "; ".join(msg) + f"; (A) - (B) {mp.nstr(parts['A']['D1pr'] - parts['B']['D1pr'], 4)}")
        prev = parts
    st = t2_steps()
    say(f"9. section 92's T2 steps at omega 5 (run 69's set, no psteep; stored records): rung 7 of r4x - r4's T2 "
        f"{mp.nstr(st['check rung 7 = r4'], 3)}; rung 9/rung 8 {mp.nstr(st['ratio 9/8'], 5)}, geometric rest "
        f"{mp.nstr(st['rest'], 4)}")
    for f in ("B", "A"):
        s = st[f]
        say(f"   ({f}): s ladder's tail {mp.nstr(s['tail'], 5)}, c <= 2 step {mp.nstr(s['c2'], 5)}, degree 5 step "
            f"{mp.nstr(s['deg5'], 4)}; tail + c step {mp.nstr(s['tail'] + s['c2'], 5)} "
            f"({mp.nstr(abs(sl['D1']) * (s['tail'] + s['c2']), 3)} in I1 at |dI1/dD1|)")
    say("10. u_BC by the slopes (I1 with the printed pair minus I1 with the cusp pair; each pair with its own kappa; "
        f"omega {KAPPA_BASIS} basis):")
    for om, cu in cus.items():
        try:
            d1pr(om)
        except KeyError:
            continue
        for f in ("B", "A"):
            tot, p = u_bc(om, f, cu=cu)
            say(f"   Phi({om}) ({f}): {mp.nstr(tot, 4)} in I1 (B1 {mp.nstr(p['B1'], 3)}, C1 {mp.nstr(p['C1'], 4)}, D1 "
                f"{mp.nstr(p['D1'], 4)}); in E_L1 {mp.nstr(2 * tot / (3 * mp.pi), 3)}")
    return lines, cus, sl


def main(argv):
    if argv and argv[0] == "d1pr":
        workers = int(argv[1])
        print("W3c run 121: D1,pr in reading (b) on Phi(omega) with the rule's delta psi (run 69's set plus "
              f"psteep_set{PSTEEP}), by he_2p_t2.one_row unchanged (NOTES.md section 137). Estimates on finite bases.",
              flush=True)
        for om in (int(a) for a in argv[2:]):
            rec = d1pr_build(om, workers)
            print(f"omega {om}: N {rec['N']} (psteep {rec['N_psteep']}), D1 (b): form (A) {rec['D1_b_A']}, form (B) "
                  f"{rec['D1_b_B']}; {rec['seconds']} s", flush=True)
    elif argv and argv[0] == "steps":
        workers = int(argv[1]) if len(argv) > 1 else 4
        om = int(argv[2]) if len(argv) > 2 else 7
        print(f"W3c run 121, after the push: section 92's T2 steps on Phi({om}) with the rule's delta psi (run 69's set on "
              f"r4x, and with c <= 2, each with psteep_set{PSTEEP}), by he_2p_t2.one_row unchanged (NOTES.md section 137). "
              "Estimates on finite bases.", flush=True)
        for v, rec in t2_steps_build(om, workers).items():
            print(f"{v}: N {rec['N']}, T2 (A) {rec['T2_A']}, (B) {rec['T2_B']}; {rec['seconds']} s", flush=True)
        for f, d in t2_steps_rule(om).items():
            print(f"({f}): rungs 8 and 9 {mp.nstr(d['rungs 8, 9'], 6)}, tail with the rest {mp.nstr(d['tail'], 6)}, "
                  f"c <= 2 step {mp.nstr(d['c2'], 6)}", flush=True)
    elif argv and argv[0] == "gap":
        print("W3c run 121: section 122's build (he_2p_d1_gap.build) with psteep_set('r4', 3) in delta psi's basis "
              "(NOTES.md section 137). Estimates on finite bases.", flush=True)
        gap_build(4, int(argv[1]) if len(argv) > 1 else 4)
    elif argv and argv[0] == "gap_read":
        lines, _, _ = gap_read()
        with open(os.path.join(HERE, "he_el1p_const_gap_output.txt"), "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
    elif argv and argv[0] == "check":
        lines, _, _ = check()
        with open(OUTPUT, "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
    else:
        print(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
